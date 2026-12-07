# Independent scalar labels on an exact mediator background

Four uncoupled massive polar mediators can supply independent scalar labels on a local patch of a smooth periodic solution near the vacuum. A fifth zero-background spectator then gives a relational linear observable with a nonzero Peierls pairing. The exact background comes from solving the periodic constraints with a homogeneous volume correction. [Periodic constraint construction](https://github.com/the-omega-institute/trureturing-experiments/pull/1732) · [The finite mediator Peierls algebra](https://github.com/the-omega-institute/trureturing-experiments/pull/1726) · [Research issue #1733](https://github.com/the-omega-institute/trureturing-experiments/issues/1733)

## Exact initial data with active labels

Use the finite modified mediator action with \(M_P^2=c_{14}=1\), \(c_{13}=0\), \(c_2=13/12\), \(c_A^2=3/4\), and periodic coordinates of period \(2\pi\). The four label species have squared speed \(1/4\) and distinct squared masses
\[
M_0^2=1/8,\qquad M_1^2=1/10,\qquad M_2^2=3/20,\qquad M_3^2=1/4 .
\]
Use no acceleration couplings. The spectator \(Y\) has squared speed \(1/4\), squared mass \(1/3\), and zero initial data. These choices give strict positive submetric characteristic speeds for the non-tensor modes at the vacuum.

Use \(N=1\), zero shift, and the unit æther aligned with the initial metric normal \(n\), with \(\nabla_n u=0\) there. Prescribe the tangential covariant label components and their normal covariant derivatives by
\[
X_0=\epsilon e_1,\qquad \nabla_nX_0=\epsilon e_1,\qquad
X_i=\epsilon e_i\cos x_i,\qquad \nabla_nX_i=0 \quad (i=1,2,3).
\]
Here \(e_i=dx_i\), and the temporal components are fixed by the algebraic constraints. Correct the spatial metric by a mean-zero conformal scalar \(\phi\) and the curvature by a mean-zero longitudinal trace-free term, so that \(\gamma=e^{2\phi}I\) and \(\operatorname{tr}K=\epsilon T\).

The projected vacuum derivatives in these two correction columns are \(-4\Delta\) and \(\operatorname{div}\mathbb L\), invertible on the mean-zero periodic spaces. The same two implicit-function steps as for the standing mediator problem apply. The first-order fields now solve the linearized equations because the mediator stress is quadratic at zero field and the linear massive spatial modes evolve freely. The mean-zero correction is \(O(\epsilon^2)\) in a Sobolev norm controlling \(C^1\). Each coordinate reflection preserves the seed data when accompanied by a sign flip of every species whose covector points in the reflected direction. These sign flips preserve the full action since the couplings vanish and the species terms are quadratic. Invariance and uniqueness of the projected solution make the corresponding component of the mean momentum vanish.

The homogeneous temporal seed contributes \(9/16\) to the quadratic energy per volume. Each standing spatial seed contributes \((c_X^2+M_i^2)/4\), giving \(7/80,\ 1/10,\ 1/8\). Their total is \(7/8\). The volume term contributes \(-7T^2/8\). The integrated lapse second variation therefore has the same normalized coefficient \(7(T^2-1)/4\) as in the standing case, by the off-shell Noether identity. Its derivative in \(T\) at one is \(7/2\). Solving the rescaled mean lapse equation supplies \(T(\epsilon)\) with \(T(0)=1\), and the local gauge evolution gives the exact smooth background. The spectator remains zero, since its equation is homogeneous in that species.

## An independent scalar label patch

Use the natural scalars \(S^A=g^{-1}(X_A,X_A)\). At the initial time their values are \(\epsilon^2e^{-2\phi}\) for \(S^0\) and \(\epsilon^2e^{-2\phi}\cos^2 x_i\) for \(S^i\). Metric compatibility and the prescribed normal covariant derivatives give \(\partial_tS^0=2\epsilon^2e^{-2\phi}\) and \(\partial_tS^i=0\), with lapse one and shift zero. At the spatial point \(x_i=\pi/4\) the scaled spatial derivative matrix is
\[
\frac{\partial_j S^i}{\epsilon^2e^{-2\phi}}=-\delta_{ij}-\partial_j\phi .
\]
The time entries of the three spatial labels vanish exactly, so the determinant of the full Jacobian \(J^A{}_\mu=\partial_\mu S^A\) is
\[
-2\epsilon^8e^{-8\phi}\left(1+\sum_j\partial_j\phi\right).
\]
This is nonzero for sufficiently small nonzero \(\epsilon\). The inverse function theorem supplies an actual local diffeomorphism between a spacetime patch and its label image.

## A nonzero relational linear pairing

Let \(F=g^{-1}(Y,X_0)\). Its background value and gradient vanish since \(Y=0\), so its variation at fixed labels reduces to \(g^{-1}(\delta Y,X_0)\). This is a nonzero local linear observable in the decoupled spectator block of the Hessian. The quadratic spectator action has no mixed Hessian with the other fields at \(Y=0\), and its orthogonality condition for the perturbation is purely algebraic there.

Use spatial covariant spectator slots and the coordinate density pairing. At the initial time their positive temporal kinetic matrix is \(K=\sqrt{\det\gamma}\,\gamma^{-1}=e^\phi I\), since the æther is normal. The evaluator of \(F\) is \(l=\epsilon e^{-2\phi} e_1\) in these coordinates. In the sign convention where the Hessian has leading term \(-K\partial_t^2\), its causal Green kernel satisfies \(\Delta(s,s)=0\) and \(\partial_t\Delta(t,s)|_{t=s}=-K(s)^{-1}\). This follows from the zero retarded and advanced initial position and the velocity jump at a temporal source impulse.

Take a real nonzero spatial bump \(\zeta\) compactly supported inside the label patch at the initial slice. The time kernel for the pairing of these spatially smeared observables has equal-time derivative
\[
\left.\partial_t\left\langle \zeta l(t),\Delta(t,s)\zeta l(s)\right\rangle\right|_{t=s=0}
=-\epsilon^2\int\zeta^2e^{-5\phi}\,d^3x <0 .
\]
The integral is nonzero because the temporal kinetic matrix is positive. The spatially smeared kernel depends smoothly on nearby times by the spectator evolution. Choose two sufficiently narrow smooth time smears at nearby unequal times so their Peierls pairing is nonzero. Push these compact spacetime densities forward to the label image using the absolute Jacobian. They give genuine label-space smears of the local relational linear observable. The pairing remains constrained by the physical metric cone. Interacting relational products and state construction on this background remain open. [Relational perturbation method](https://arxiv.org/abs/1605.02573)

## Replay

The rational fixture checks the volume coefficient, the scaled label determinant and the local kinetic pairing. The exact constraint argument and wave Green function control the spacetime observables.

```text
python3 ch39-exact-relational-labels.py
```
