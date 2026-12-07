# Large reference mass at bounded momentum and at fixed velocity

In the relative curl algebra on the curved LRS torus, the large-mass limit recovers the bare field strongly on every fixed finite-particle sector. A high-momentum spectator prevents operator-norm convergence on those sectors. In momentum bands centered at \(Mv\), the limiting observables instead have spatial tests translated at velocity \(-v\) in the convention below. Their commutator can remain nonzero between definite-momentum states even when the original smooth spacetime windows are metric-spacelike separated. [Finite-reference recoil](https://github.com/the-omega-institute/trureturing-experiments/issues/1810) · [Curved local curl state](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)

## Momentum bands

Work in the relative Fock identification for the independent free reference with coordinate kinetic energy \(P^2/(2M)\). The field translations are \(U(a)=e^{-ia\cdot P}\). Use the Fourier expansion with creation operators of momentum \(k\) multiplying \(e^{-ik\cdot x}\); then \(U(a)j(t,x)U(a)^*=j(t,x+a)\). Write \(A(t)=j(t,f)\) for one real normalized curl component with a fixed smooth real spatial test, and fix the reference epoch \(t_0\). Set
\[
 A_M(t)=\operatorname{Ad}e^{i(t-t_0)P^2/(2M)}A(t),
 \qquad
 A^v(t)=\operatorname{Ad}e^{i(t-t_0)v\cdot P}A(t).
\]
In the latter observable the test is \(x\mapsto f(x+(t-t_0)v)\), whose support is \(\operatorname{supp} f-(t-t_0)v\) modulo the torus periods.

Let \(Q_N\) project onto at most \(N\) particles and \(D=P-Mv\). The shift of the kinetic quadratic gives
\[
 A_M(t)=\operatorname{Ad}e^{i(t-t_0)D^2/(2M)}A^v(t).
\]
Define \(C_0(A,N)=\|A(t)Q_N\|\),
\[
 C_1(A,N)=\left(\sum_i\|[P_i,A(t)]Q_N\|^2\right)^{1/2},
 \qquad
 C_2(A,N)=\left\|\sum_i[P_i,[P_i,A(t)]]Q_N\right\|.
\]
For each operator in these norms the output is taken in full Fock space. They are bounded uniformly on a compact interior time interval. Indeed a linear field and its spatial translation derivatives have creation and annihilation coefficients with finite weighted one-particle \(\ell^2\) norms. The spatial test has Schwartz Fourier coefficients, while the curved mode reconstruction, curl multipliers, and all required time derivatives have polynomial bounds there. Creation and annihilation have bounds \(\sqrt{N+1}\|h\|\) and \(\sqrt N\|h\|\) on \(Q_N\). The same commutator norms hold after either conjugation since the conjugating unitaries commute with \(Q_N\) and all \(P_i\).

For \(\psi\in Q_N\operatorname{Dom}|P|\), the explicit bound is
\[
 \|(A_M(t)-A^v(t))\psi\|
 \le \frac{|t-t_0|}{M}
       \left(C_1(A,N)\,\||D|\psi\|+\tfrac12 C_2(A,N)\|\psi\|\right).
\]
On finite-mode vectors this follows by differentiating the shifted-square conjugation and expanding
\[
 [D^2,A^v]=2\sum_i[P_i,A^v]D_i+\sum_i[P_i,[P_i,A^v]].
\]
One can first truncate the field coefficients to finitely many modes, so the differentiation is an ordinary finite-support matrix operation on any finite-support input. Weighted one-particle convergence removes the truncation in the bound. Finite-mode input vectors are dense in the graph norm of \(|P|\) on each finite-particle sector, which gives the stated domain. Cauchy–Schwarz yields the product \(C_1(A,N)\||D|\psi\|\). The unitaries leave this norm unchanged inside the Duhamel integral. In particular the estimate holds in operator norm on the joint input band \(Q_N\mathbf1_{\{|P-Mv|\le R\}}\) with \(\||D|\psi\|\le R\|\psi\|\).

At \(v=0\) this proves strong convergence on the fixed finite-particle sector, uniformly in \(t\) on any compact interval. For fixed vectors outside the momentum domain, use graph-core approximations and the uniform bounds \(\|A_M Q_N\|=\|A Q_N\|\). For the failure of norm convergence, assume \(t\ne t_0\) and \(A(t)\) has a nonzero creation coefficient \(a_k(t)\) in a fixed curl oscillator \(k\) with nonzero horizontal momentum. Choose \(v\) with \((t-t_0)k\cdot v=\pi\) and a nonaxial reciprocal-lattice spectator \(p_M=Mv+O(1)\), distinct from \(k\) at large \(M\). Such a choice is obtained by rounding to the lattice and, if necessary, adding a bounded horizontal lattice offset. The one-to-two matrix element is
\[
 \langle 1_{p_M},1_k|(A_M-A)|1_{p_M}\rangle
 =a_k(t)\!\left(
  e^{i(t-t_0)(k\cdot p_M+|k|^2/2)/M}-1\right)
 \longrightarrow -2a_k(t).
\]
The two oscillators are distinct, so the creation coefficient carries no additional occupation factor. The norm therefore fails to converge from \(Q_N\) to full Fock space for \(N\ge1\). With both input and output compressed to \(Q_N\), the witness applies for \(N\ge2\). The \(N=0\) double compression vanishes and the \(N=1\) double compression converges in norm, since its only blocks are vacuum-to-one-particle and its adjoint, with square-summable coefficients and pointwise convergent phases.

## The commutator at a fixed velocity

Use \(B(t')=j(t',g)\) for a second smooth spatial test, with the corresponding definitions \(B_M,B^v,C_j(B,N)\). On \(Q_N\) the translated field obeys
\[
 \||D|B^v\psi\|\le C_0(B,N)\||D|\psi\|+C_1(B,N)\|\psi\|.
\]
This follows from \(D_iB^v=B^vD_i+[P_i,B^v]\) in the norm of the three-component vector. Thus a second field can be applied without requiring a hard momentum cutoff on the intermediate state. Put \(\tau=t-t_0\) and \(\sigma=t'-t_0\). The product difference obeys
\[
\begin{split}
 M\|(A_MB_M-A^v B^v)\psi\|
 &\le |\sigma|\,C_0(A,N+1)
       \big(C_1(B,N)\||D|\psi\|+\tfrac12C_2(B,N)\|\psi\|\big)\\
 &\quad+|\tau|\,C_1(A,N+1)
       \big(C_0(B,N)\||D|\psi\|+C_1(B,N)\|\psi\|\big)\\
 &\quad+\tfrac12|\tau|\,C_2(A,N+1)C_0(B,N)\|\psi\|.
\end{split}
\]
Expand the difference as \(A_M(B_M-B^v)+(A_M-A^v)B^v\) and apply the two preceding estimates. Interchanging the fields gives the commutator bound. In particular on a band \(|P-Mv|\le R\) both bounds are \(O((R+1)/M)\) with fixed tests and compact time windows. These estimates also apply to fixed smooth time smearings by integration in \(t,t'\), using the weighted tests in the limiting translates.

Let \(\psi_M\) be a normalized one-particle spectator of definite nonaxial momentum \(p_M=Mv+O(1)\). The two translated linear fields have a scalar CCR commutator. If \([A^v(t),B^v(t')]=iE_v(t,t')I\), then
\[
 \|([A_M(t),B_M(t')]-iE_v(t,t')I)\psi_M\|=O(M^{-1}).
\]
The same statement holds after the fixed smooth time integrations with \(E_v\) integrated against the two time tests. The sequence of spectator states retains its limiting velocity as the reference mass grows. The same estimate at \(v=0\) recovers locality for fixed momentum bands whose width is \(o(M)\).

## Smooth separated supports

Fix a real smooth \(f\) in a small coordinate ball with nonzero horizontal derivative and let \(g\) be a spatial translate supported in another ball at positive torus distance. On a compact interior interval a finite constant bounds the coordinate speed of metric causal curves. Thus \(f\) at \(t_0+\tau\) and \(g\) at \(t_0\) are metric-spacelike separated for all sufficiently small \(|\tau|\). At equal time the normalized curl field satisfies \([j(t_0,g),\dot j(t_0,g)]=i\mathcal K_g I\) with \(\mathcal K_g>0\). In a convention with canonical spatial measure, \(\mathcal K_g=\int|\nabla_\perp g|^2\) in that measure. A fixed positive factor converts between coordinate and probability-Haar normalizations. This identity follows from \(j_k=|k_\perp|q_k\) and \(p=\dot q+Lq\) for the canonical pair. Smooth tests and the compact-time mode bounds justify the differentiation of the scalar commutator. It follows that
\[
 [j(t_0+\tau,g),j(t_0,g)]
       =-i\tau\mathcal K_g I+O(\tau^2)
\]
and hence is nonzero at sufficiently small \(\tau\ne0\). Choose one such \(\tau\) and take \(v\) so that \(f(x+\tau v)=g(x)\). The shifted \(B^v\) at the epoch has the unchanged profile \(g\), so the displayed timelike-window calculation gives the translated commutator at these two selected times.

Choose real nonnegative unit-integral time weights in sufficiently small neighborhoods of the two selected times. The original tests remain metric-spacelike separated because the spatial separation has a positive margin. Their bare commutator is zero by the local curl causal kernel. The shifted profiles now vary smoothly with time. Continuity of the two-time translated commutator makes its weighted integral nonzero for narrow enough windows. The product estimates show that the definite-momentum spectator matrix elements of the corresponding moving-reference commutator converge to this nonzero scalar. The construction uses the independent coordinate kinetic reference of the finite-recoil model, which permits arbitrarily chosen finite coordinate velocities. [Curved curl causal kernel](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)

## Replay

The rational replay verifies the momentum increment and shifted-square phase identity, a family with a limiting negative creation phase, and strict time and space separation inequalities for the translated-window construction. The curved commutator and operator convergence follow from the analytic estimates.

~~~sh
python3 -B ch39-torus-reference-velocity.py
~~~
