# Causal support of the full linear æther shear response

The full æther acceleration response required a cancellation between its transverse and longitudinal parts. The æther shear tests all three spin sectors. Its fourth-order spatial projector requires two moment cancellations to preserve support. [Full acceleration response](https://github.com/the-omega-institute/trureturing-experiments/pull/1688) · [Research issue #1689](https://github.com/the-omega-institute/trureturing-experiments/issues/1689)

Use the flat direct Einstein–æther model with \(c_{13}=0\), \(\alpha=c_{14}\in(0,2)\), \(c_2>0\), and a finite acceleration-coupled multiplet with \(c_j,M_j>0\) and \(\sum_j\beta_j^2/M_j^2\le(2-\alpha)/\alpha\). The tensor speed is one. Write \(c_A,c_S\) for the positive transverse and scalar æther speeds and set \(v=\max(\{1,c_A,c_S\}\cup\{c_j\})\). Let \(Q_{ij}=M_P\,\delta\sigma_{ij}\), where \(\sigma\) is the spatially projected symmetric trace-free derivative of the unit æther. Use the physical source term \(+\int J_{ij}Q_{ij}\) with a symmetric trace-free test \(J\). The observable is gauge invariant at the flat linearization because the background shear vanishes.

## Modal sources and the instantaneous response

Take \(\mathbf k=K n\), \(K>0\), \(|n|=1\). Use the Frobenius norm on the space of symmetric trace-free matrices. The scalar basis tensor is \(E_0=\sqrt{3/2}(nn^{\mathsf T}-I/3)\). The two vector basis tensors are \((ne^{\mathsf T}+en^{\mathsf T})/\sqrt2\) for an orthonormal basis \(e\perp n\). The orthogonal remainder is the transverse trace-free tensor sector.

- In the tensor sector \(H=M_P h^{TT}/2\) is canonical, and \(Q_2=\dot H\) in each orthonormal component. With wave force \(-\dot J_2\), its response is \(-\partial_t^2(\theta g_2)\). Since \(g_2(0)=0\), \(\dot g_2(0)=1\), the instantaneous term is \(-\delta(t)J_2\) in convolution notation.
- In the vector sector set \(A=M_P\sqrt\alpha\,a_T\) and \(Z=M_P\mathcal B_T\), where \(\mathcal B_T\) is the invariant metric shift. The shear in one normalized vector basis direction is \(iK(A/\sqrt\alpha-Z)/\sqrt2\). The Einstein shift term is \(+K^2|Z|^2/4\), while the canonical dynamical \(A\) field has the acceleration mediator coupling. Solving for \(Z\) with its source gives contact \(-\delta(t)J_1\). The noncontact response carries the factor \(K^2/(2\alpha)\) from its two \(A\) vertices.
- In the scalar time gauge set \(S=\Delta B\) for the shift potential. The normalized shear is \(Q_0=-M_P\sqrt{2/3}\,S\). The shift square is \(-M_P^2c_2|S-S_0|^2/2\) with \(S_0=(2+3c_2)\dot\psi/c_2\). Its source produces the contact \(+2\delta(t)J_0/(3c_2)\). The reduced shear is a multiple of \(\dot\Psi\) for \(\Psi=M_P\sqrt{\mathcal K}\,\psi\), \(\mathcal K=2(2+3c_2)/c_2\), and its coefficient squared is \(\mathcal K/6\). Two time-derivative vertices give contact \(-(\mathcal K/6)\delta(t)J_0\). The sum is \(-\delta(t)J_0\). The shear source has no scalar lapse term.

Thus the total contact is \(-\delta(t)\delta^{(3)}(\mathbf x)\) times the identity on symmetric trace-free matrices. This calculation includes the shift variations before solving the constraints.

## The noncontact coefficients

Write \(s=K^2\), let \(\tau>0\) be the real Laplace frequency, and put
\[
J(\tau,s)=\sum_j\frac{\beta_j^2}{\tau^2+M_j^2+c_j^2s},
\qquad R(\tau,s)=\frac{J(\tau,s)}{1+J(\tau,s)},\qquad
h^2=\frac4{\mathcal K\alpha}.
\]
With \(c_S^2=h^2(2-\alpha)/2\), the Laplace transforms of the three noncontact responses are
\[
f_2=\frac{s}{\tau^2+s},\qquad
f_1=\frac{s}{2\alpha(\tau^2+c_A^2s+\tau^2J)},\qquad
f_0=\frac{\mathcal K}{6}\left(1-\frac{\tau^2}{\tau^2+c_S^2s-h^2sR}\right).
\]
The scalar denominator follows from the longitudinal stiffness with its rank-one mass correction. All three coefficients are radial causal scalar distributions before multiplication by the spin projectors. For spin two this is the free wave kernel with temporal derivatives. For spin one it follows from the local extension of the transverse wave–mediator equations and a Laplacian. For spin zero the local scalar–vector extension with a wave source for \(\Psi\) supplies the \(\Psi\)-to-\(\Psi\) component, followed by the two time derivatives and explicit contact subtraction. The energy estimates for the two extensions give support at speeds at most \(v\).

Each coefficient vanishes at \(s=0\). Their first derivatives there are
\[
f_2'=\frac1{\tau^2},\qquad
f_1'=\frac{1-R(\tau,0)}{2\alpha\tau^2},\qquad
f_0'=\frac{2-\alpha-2R(\tau,0)}{3\alpha\tau^2}.
\]
The spin zero projector contributes \(\tfrac32n_in_jn_kn_l\), the spin one projector contributes \(-2n_in_jn_kn_l\), and the spin two projector contributes \(\tfrac12n_in_jn_kn_l\) to their quartic parts. Thus the quartic coefficient \(F=\tfrac12f_2-2f_1+\tfrac32f_0\) vanishes to second order in \(s\), since the three displayed derivatives give \(F'(\tau,0)=0\). The terms with two factors of \(n\) each have a scalar coefficient formed from the \(f_j\), and hence have zero constant term at \(s=0\).

## Support of the tensor response

After any compact time test supported in \(t\le T\) for \(T>0\), the three scalar spatial distributions are supported on the ball of radius \(vT\). Their spatial integrals vanish, and the quartic combination also has vanishing second spatial moment. These statements follow from the displayed Taylor coefficients and uniqueness of the causal Laplace transform in time. The finite local wave systems give polynomial bounds on the retarded coefficients, including time derivatives and the angularly invariant spatial moments at rest. One can obtain the second moments by differentiating the finite Fourier systems twice in spatial momentum at zero and applying their zero-momentum retarded equations. The resulting time convolutions have polynomial growth.

For a radial compact distribution of zero total mass, convolution with the three-dimensional Newton kernel gives a radial harmonic and decaying exterior potential with zero monopole, so the potential stays supported in the original ball. This handles every term with two factors of \(n\) by taking two derivatives of one such potential. For the quartic coefficient let \(U\) be its first compact potential, with \(-\Delta U=F\) after time smearing. Since \(\langle F,|\mathbf x|^2\rangle=-6\langle U,1\rangle=0\), the potential \(U\) also has zero total mass. The second Newton potential is again supported in the ball. Four derivatives recover the quartic projector term with the same support. Time tests localized to the exterior of the speed-\(v\) cone therefore detect no response. This also covers scalar saturation, using the nonnegative completed energy.

The full linear retarded shear response is metric-causal when all bare speeds are at most one. The proof treats this flat observable and its local source. It leaves nonlinear curvature and relational operator supports open.

## Replay

The rational replay checks the contact sum, the spin projectors, and their quartic cancellation using an active mediator budget. A signed radial shell fixture checks the two independent moment cancellations required for a compact second Newton potential.

```text
python3 ch39-aether-shear-causality.py
```
