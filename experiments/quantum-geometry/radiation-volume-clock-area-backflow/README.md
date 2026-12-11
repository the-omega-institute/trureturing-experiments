# Relational area backflow in the exact volume clock

Classical homogeneous transverse area increases along the expanding branch. In the commuting volume-clock quantum ordering, the mean logarithmic area also increases on the natural position domain. However, the probability of lying above a fixed area threshold can decrease over a finite increasing clock interval. The obstruction persists in any nonzero scalar-charge fiber and even for states with momentum supported entirely in the positive classical shear sector.

## Moving area coordinate and its velocity

In the homogeneous volume-clock reduction use the canonical pair \(u,p\), the conserved homogeneous scalar charge \(J\), and the increasing dimensionless volume reading \(Q=(2/3)\log(V/V_*)\). The transverse area is \(V_*^{2/3}e^{Q-u}\). At fixed \(J\), the exact volume-clock Hamiltonian is
\[
 H_Q(p)=\sqrt{p^2+m(Q)^2},\qquad
                    m(Q)^2=C_sJ^2+D e^Q,\qquad C_s,D>0 .
\]
In particular \(m(Q)>0\) for every finite \(Q\), also in the scalar-free fiber. The momentum spectrum is conserved, and the exact dynamics are the commuting Hamiltonians established for this reduction. The proof here uses the same relational canonical measurement of area at each volume reading. [Exact charged homogeneous volume-clock quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/ef8b10576db5824b10c855a90082093d27fb1dd7/experiments/quantum-geometry/radiation-charged-volume-clock/README.md)

Set \(x=Q-u\) and \(k=-p\). A state in the moving position representation is \(\psi_Q^x(x)=\psi_Q^u(Q-x)\). Its momentum amplitude \(g_Q(k)=e^{-ikQ/\hbar}\widehat\psi_Q^u(-k)\) evolves by the multiplier
\[
      F_Q(k)=\sqrt{k^2+m(Q)^2}+k,\qquad
      F_Q'(k)=1+\frac{k}{\sqrt{k^2+m(Q)^2}}>0.
 \tag{1}
\]
The Fourier convention is \(\psi_Q^x(x)=(2\pi\hbar)^{-1/2}\int e^{ikx/\hbar}g_Q(k)dk\). Classically \(dx/dQ=F_Q'(k)\). The position expectation under this quantum unitary has derivative \(\int F_Q'(k)|g_Q(k)|^2dk>0\) on the domain of \(x=i\hbar\partial_k\). Indeed differentiating the explicit phase gives that Heisenberg identity. The derivative multiplier is bounded by two, so this unitary preserves the position domain over finite clock intervals.

A stronger proposed relation would require the area probability laws to be ordered by their cumulative distributions as \(Q\) increases. Such an ordering is necessary for random trajectories that are almost surely increasing and reproduce these equal-reading measurements. We show that it fails.

## Half-line probability derivative

Let \(Q_0\) be an arbitrary finite clock reading. Use real or complex \(g\in C_c^\infty(\mathbb R)\) where \(g=g_{Q_0}\). Such initial states are in every domain needed for the following differentiation. Smoothness in \(k\) and the common compact support give rapid spatial decay of the Fourier transforms and their \(Q\) derivatives on compact clock intervals.

The area measurement exceeding \(V_*^{2/3}\) is the position event \(x>0\). Differentiating its probability at \(Q_0\), write \(F=F_{Q_0}\). The exact identity is
\[
 \left.\frac{d}{dQ}\int_{0}^{\infty}|\psi_Q^x(x)|^2 dx\right|_{Q_0}
 =\frac1{2\pi\hbar}\iint \overline{g(k)}g(l)
                        \frac{F(k)-F(l)}{k-l}\,dk\,dl .
 \tag{2}
\]
To see this directly, first integrate against \(e^{-\epsilon x}\) over \(x>0\). Differentiating the two Fourier amplitudes gives \(i(F(k)-F(l))/\hbar\), and the spatial integral yields \([\epsilon-i(l-k)/\hbar]^{-1}\). The product equals the real divided difference in (2) times a complex factor of modulus at most one converging to one for \(k\ne l\). The divided difference extends continuously to the diagonal as \(F'(k)\) and is bounded by two. Dominated convergence on the compact support proves (2); dominated convergence in \(x\) also recovers the derivative of the original half-line probability.

## Negative two-momentum form

For the positive \(m=m(Q_0)\) in (1), parameterize \(k=m\sinh\theta\). For two distinct momenta \(k_1,k_2\), let the two rapidities be \(\theta_1,\theta_2\). Their diagonal and off-diagonal divided differences are
\[
 d_i=\frac{e^{\theta_i}}{\cosh\theta_i},\qquad
 c=\frac{F(k_1)-F(k_2)}{k_1-k_2}
    =\frac{e^{(\theta_1+\theta_2)/2}}{\cosh((\theta_1+\theta_2)/2)}.
\]
The second equality uses
\((\sqrt{k_1^2+m^2}-\sqrt{k_2^2+m^2})/(k_1-k_2)
=(k_1+k_2)/(\sqrt{k_1^2+m^2}+\sqrt{k_2^2+m^2})\).
The matrix \(L=\begin{pmatrix}d_1&c\\c&d_2\end{pmatrix}\) has positive diagonal and strictly negative determinant. In fact, putting \(b=(\theta_1+\theta_2)/2\) and \(d=(\theta_1-\theta_2)/2\),
\[
 \det L=e^{2b}\left[
  \frac1{\cosh^2 b+\sinh^2 d}-\frac1{\cosh^2 b}\right]<0 .
\]
This is an exact negative quadratic form for every pair of distinct momenta, including any pair of strictly negative momenta, which corresponds to strictly positive conserved shear \(p>0\).

To obtain a normalized vector on the line, fix distinct negative \(k_1,k_2\) and a real nonnegative smooth bump \(w\) of compact support in \((-1,1)\), with positive integral and \(L^2\)-norm one. For small \(\epsilon>0\) form the disjoint normalized packets
\[
 w_{i,\epsilon}(k)=\epsilon^{-1/2}w((k-k_i)/\epsilon).
\]
They have strictly negative momentum support. Set \(v=(d_2,-c)/\sqrt{d_2^2+c^2}\), and \(g_\epsilon=v_1 w_{1,\epsilon}+v_2 w_{2,\epsilon}\). The sign is strict because \(v^\top L v=d_2(d_1d_2-c^2)/(d_2^2+c^2)<0\). By continuity of the divided difference, the double integral in (2), divided by \(\epsilon(\int w)^2\), tends to \(v^\top L v\). Thus the derivative of the above-threshold area probability is negative for all sufficiently small positive \(\epsilon\). The derivative exists at every finite clock reading for these smooth states, and it is continuous near \(Q_0\), so there is a finite increasing-clock interval on which the probability decreases.

At the same time (1) gives strictly positive mean logarithmic area velocity and strictly positive classical area velocity for every momentum in the state. The positive classical velocities therefore do not entail the stochastic ordering of the quantum area laws. This is a relational version of quantum probability backflow. [Bracken and Melloy, probability backflow and a dimensionless quantum number](https://doi.org/10.1088/0305-4470/27/6/040)

For the real scalar direct integral, the same example can be realized by a normalized scalar momentum amplitude supported in a sufficiently narrow smooth neighborhood of any selected nonzero \(J\). In that neighborhood the negative form for the fixed pair persists by continuity of \(m(Q_0,J)\). Use a product initial momentum amplitude \(g_\epsilon(k)\chi(J)\). Area projection is independent of \(J\), so the negative probability derivative integrates over the scalar-charge law \(|\chi(J)|^2dJ\). Both the scalar and shear representations remain on their regular expanding branches.

This obstruction is scoped to the sharp equal-volume-clock area measurement in the stated quantum ordering. It rules out an almost surely nondecreasing classical area trajectory model reproducing these marginals for all states. The classical canonical equivalence of the two clocks by itself gives no corresponding quantum change-of-clock instrument.

## Replay

The standard-library companion checks the rapidity formula, the strict determinant sign, the limiting negative two-packet form, and a finite forward probability-transfer diagnostic using the exact time-dependent multiplier.

~~~sh
python3 -B ch39-radiation-volume-clock-area-backflow.py
~~~
