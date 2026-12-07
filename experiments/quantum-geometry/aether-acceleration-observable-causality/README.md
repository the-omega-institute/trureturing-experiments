# Causal support of the full linear æther acceleration response

The acceleration-mediator model gives metric-cone support separately for local transverse twist and a set of local scalar observables. The full æther acceleration uses both sectors and couples directly to the scalar lapse. We compute its complete linear source-to-response kernel about the same flat vacuum. [Acceleration mediator](https://github.com/the-omega-institute/trureturing-experiments/pull/1677) · [Scalar locality](https://github.com/the-omega-institute/trureturing-experiments/pull/1684) · [Research issue #1686](https://github.com/the-omega-institute/trureturing-experiments/issues/1686)

Use the finite acceleration-coupled multiplet, \(c_{13}=0\), \(\alpha=c_{14}\in(0,2)\), and the scalar stability bound \(\sum_j\beta_j^2/M_j^2\le(2-\alpha)/\alpha\), including equality. Let \(c_A,c_S,c_j\) be the positive transverse æther, scalar æther and mediator speeds, and \(v=\max(\{c_A,c_S\}\cup\{c_j\})\). Let the normalized gauge-invariant linear observable be \(Q_i=M_P\sqrt\alpha\,\delta(u^\nu\nabla_\nu u_i)\). Add a local source with sign \(+\int J_i Q_i\). At nonzero spatial momentum use \(P_L=\mathbf k\mathbf k^{\mathsf T}/K^2\), \(P_T=I-P_L\) to compute the response. These projectors will cancel in the contact term and can be removed from the noncontact support argument.

## The two contact terms

In transverse variables \(A_T=M_P\sqrt\alpha\,a_T\), the acceleration is \(\dot A_T\). The source \(J_T\cdot\dot A_T\) gives wave force \(-\dot J_T\) and leaves the transverse metric shift constraint homogeneous. Let the scalar retarded wave kernel per transverse component be \(G_A(t,\mathbf k)=\theta(t)g_A(t,\mathbf k)\), normalized by \(g_A(0)=0\) and \(\dot g_A(0)=1\). The response of \(\dot A_T\) is represented by \(-\partial_t^2 G_A\), so its contact term is \(-\delta(t)P_T\) and its noncontact coefficient is \(f_T=-\theta(t)\partial_t^2 g_A\).

In the scalar time gauge \(u_i=0\), \(Q_L=M_P\sqrt\alpha\,\nabla n\). Put \(\Psi=M_P\sqrt{\mathcal K}\,\psi\), \(h=2/\sqrt{\mathcal K\alpha}\), and \(B_L=\sum_j\beta_j X_{j,L}\). The linear scalar lapse enters the fixed-momentum action through
\[
\tfrac12|Q_L|^2+ Q_L\cdot(h\nabla\Psi+B_L+J_L).
\]
Thus the sourced constraint gives \(Q_L=-h\nabla\Psi-B_L-J_L\). Completing the square adds the source term \(J_L\cdot(-h\nabla\Psi-B_L)\) and the quadratic contact term \(-|J_L|^2/2\) to the reduced action. The contact in the longitudinal response is \(-\delta(t)P_L\). The physical contact is their sum \(-\delta(t)\delta^{(3)}(\mathbf x)I\).

## Local representatives of the noncontact coefficients

The transverse coefficient \(f_T\) is a radial causal scalar distribution. The gyroscopic two-vector equations extend to full independent spatial components without changing the transverse scalar coefficient. Their positive energy and combined wave flux give support at speeds at most \(\max(c_A,\max_jc_j)\). The derivative of this retarded solution and the contact subtraction preserve support.

For the longitudinal coefficient \(f_L\), extend the reduced scalar system locally by the full vectors \(Y_j\), as in the scalar locality calculation, and use the vector source and output for \(W=-h\nabla\Psi-\sum_j\beta_jY_j\). The extension allows an unprojected source, with forces \(h\,\operatorname{div}J\) on \(\Psi\) and \(-\beta_jJ\) on \(Y_j\). In a longitudinal mode it gives the actual constrained noncontact response of \(Q_L\). The full local extension has support at speed at most \(\max(c_S,\max_jc_j)\) by the scalar energy estimate. In its transverse sector the scalar \(\Psi\) drops out, and the response coefficient \(f_X\) is that of the mediator-only wave system with positive mass matrix \(\operatorname{diag}(M_j^2)+\beta\beta^{\mathsf T}\). This system is local, with support at speeds at most \(\max_jc_j\). Consequently \(f_L=\operatorname{tr}R_W-2f_X\) is a radial causal scalar distribution, where \(R_W\) is the full local extension response. This step establishes its support without applying a longitudinal projector to any kernel.

At \(K=0\), let \(L=\operatorname{diag}(M_j^2)+\beta\beta^{\mathsf T}\), and \(G_L(t)\) be the causal matrix kernel of the oscillator with stiffness \(L\). A unit wave velocity impulse in the transverse system fixes the conserved wave momentum \(p_A=\dot A+\beta^{\mathsf T}X\) to one for \(t>0\). Then \(\ddot X+LX=\beta\), with zero initial mediator data. Differentiating \(\dot A=1-\beta^{\mathsf T}X\) gives \(f_T(t,0)=\beta^{\mathsf T}G_L(t)\beta\). Likewise, the spatial gradients of \(\Psi\) vanish at \(K=0\) and \(f_L(t,0)=\beta^{\mathsf T}G_L(t)\beta\) from its two factors \(-\beta\). The comparison uses continuous momentum extensions of the scalar kernels at rest.

## The longitudinal term and the Newton potential

The remaining tensor is
\[
f_T I+(f_L-f_T)P_L .
\]
Both scalar coefficients have support inside \(|\mathbf x|\le vt,\ t\ge0\). To treat the projector term, smear \(F=f_L-f_T\) with a smooth time test supported in \(t\le T\) for \(T>0\). This gives a radial spatial distribution \(F_T\) supported in \(|\mathbf x|\le vT\). Its total spatial integral is zero by the exact rest comparison. The spatial Newton potential \(U_T=(4\pi|\mathbf x|)^{-1}*F_T\) is smooth, radial and harmonic outside that ball. It decays there, so the outer form is \(C/|\mathbf x|\). For compact distributions the coefficient \(C\) is \(\langle F_T,1\rangle/(4\pi)\), by convergence of the large-radius kernel and its derivatives on the source ball. Thus \(U_T\) vanishes outside. The Fourier multiplier of \(-\partial_i\partial_j U_T\) is precisely \((k_i k_j/K^2)\widehat F_T\), with the Newton inverse and no additional harmonic component. It is supported in the same ball. Time smearing with arbitrarily small upper endpoint about a point outside the cone then gives support of the full retarded projector term in the cone. The scalar kernels have ordinary distributional time evolution with the explicitly identified contact included separately.

The complete linear source response for \(Q_i\) therefore has support in the speed-\(v\) cone. It is metric-causal if the bare speeds are at most one, as in the book fixture. The result applies to the specified acceleration observable in the flat linear theory. Other local tensors and interacting observables require separate checks.

## Replay

The rational replay checks exact rest agreement of the noncontact scalar coefficients in Laplace frequency, the tensor projector contacts, and a signed radial shell fixture whose Newton potential vanishes outside the support.

```text
python3 ch39-aether-acceleration-observable-causality.py
```
