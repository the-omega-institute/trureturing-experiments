# A nonlocal corner with a positive reflection-point Hessian discriminant

For the exact marked ADM radiation trace at fixed positive volume, flat planar shape and standing scalar momentum amplitude \(\delta\), write \(w=\delta\cos\theta-y\), where \(y=-T/\Pi_*>0\). The unique periodic viscosity solution of the proper trace equation is even. Its half-cycle is determined by a monotone initial value problem. A negative reflection-point Hessian discriminant is sufficient to force a corner at \(\theta=0\).

Here the parameters \(X=10,\ \delta=9/2\) give a positive reflection-point Hessian discriminant, yet the viscosity trace has a strict corner. An exact rational enclosure proves that the contact gap at \(\theta=0\) exceeds \(1/50\). Hence local Hessian compatibility does not suffice for a regular periodic trace. [Hessian analysis](https://github.com/the-omega-institute/trureturing-experiments/pull/2398) · [Periodic viscosity solution](https://github.com/the-omega-institute/trureturing-experiments/issues/2399) · [Nonlocal question](https://github.com/the-omega-institute/trureturing-experiments/issues/2402)

## The admissible local condition

Let \(y_0=\sqrt{9+\delta^2}\) and \(t=\delta/y_0\). A regular even trace at \(\theta=0\) must have \(X t(1-t)\le3/2\). At the stated parameters \(t=3/\sqrt{13}\), and
\[
                10t(1-t)<1.398 < 3/2 .
\]
The two Hessian roots are therefore real and distinct. A positive contact gap for the unique viscosity solution excludes any smooth even periodic negative-trace solution for these parameters.

## A posteriori upper enclosure

Use the normalized half-cycle coordinate \(s=(\pi-\theta)/\pi\in[0,1]\), and let \(c(s)=-\delta\cos(\pi s)\). The half-profile \(b\) is the unique solution of
\[
 b(0)=-\delta-y_0,\qquad
 b'=\pi f(c(s),b),\qquad
 f(c,b)=H_+^{-1}(\max\{9,G(c-b)-c^2\}),
\]
where \(H(p)=R(Xp^2/36)\), \(R=12\lambda-3\lambda^{-2}\), \(z=\lambda^2-\lambda^{-1}\), \(\lambda\ge1\), and \(G(y)=y^2\) for \(y\ge3\), \(G(y)=6y-9\) below. The positive inverse \(H_+^{-1}\) is increasing. Thus \(f\) is nonnegative and decreasing in \(b\). Since \(G(y)\le y^2\), it also obeys
\[
 f(c,b)\le H_+^{-1}(\max\{9,b^2-2cb\}) .
\]

Let \(B\) be any continuous piecewise linear approximation on the uniform grid \(s_i=i/M\), with values \(B_i=B(s_i)\) increasing and negative. Its values may be supplied by a numerical proposal. Put \(e=(b-B)_+\). Monotonicity of \(f\) gives the a.e. differential inequality
\[
      e'\le[\pi f(c(s),B(s))-B'(s)]_+ .
\]
On the \(i\)-th cell \(c(s)\le c_i^+\), for any certified upper bound on \(c(s_i)\), because \(c(s)\) is increasing. Also \(B(s)\ge B_{i-1}\). Using the monotonicity in \(b\), the quadratic upper bound, and \(B_{i-1}<0\), we obtain
\[
       f(c(s),B(s))
           \le H_+^{-1}(\max\{9,B_{i-1}^2-2c_i^+ B_{i-1}\}).
\]
Choose a rational upper bound \(p_i^+\) on the latter inverse, and a rational \(\pi^+>\pi\). Integration gives the rigorous inequality
\[
 b(1)\le B_M+(b(0)-B_0)_+
                +\sum_{i=1}^M
                    [\pi^+p_i^+/M-(B_i-B_{i-1})]_+ .
\]
This estimate uses one-sided monotonicity of the exact ODE and imposes no differentiability or error bound on the method generating \(B_i\).

## The certificate

The replay uses \(M=4096\). It rounds the proposal from the pinned monotone viscosity solver to a rational grid of spacing \(10^{-10}\), then verifies monotonicity of all the rounded values. Every enclosure after this proposal is rational.

Machin's formula and alternating arctangent partial sums certify
\[
  3.141592653589793 <\pi<3.141592653589794 .
\]
The Taylor polynomial through degree 24 for cosine, with a degree-25 remainder bound and the derivative bound one for the angular interval, supplies rational \(c_i^+\). For a target \(D=\max(9,B_{i-1}^2-2c_i^+B_{i-1})>9\), rational bisection finds an upper bound \(\lambda_i^+\) on the unique root of \(12\lambda-3\lambda^{-2}=D\). The inequality at the upper point is checked by rational arithmetic. Monotonicity then gives an upper bound \(p_i^+\) by rational square-root enclosure of \(36((\lambda_i^+)^2-(\lambda_i^+)^{-1})/X\). If \(D=9\), use zero slope. Integer square-root bounds for \(y_0\) enclose the initial value and the algebraic upper profile at the terminal point.

The integrated defect is bounded by approximately \(0.0140543075\). The resulting exact inequalities imply
\[
             b(1)<-0.93144515,\qquad
             (\delta-y_0)-b(1)>0.02311824>1/50 .
\]
The decimal statements are weaker than the rational bounds computed by the replay. The second inequality proves strict failure of contact. The viscosity solution's one-sided slope magnitude at the reflection point is therefore positive, giving a genuine corner with a positive local Hessian discriminant. Regularity of the full ADM weak solution remains open.

## Replay

    python3 -B ch39-radiation-nonlocal-corner.py

The standard-library script imports the adjacent pinned viscosity solver solely to propose grid values and checks its SHA-256. For a standalone copy pass that solver's path as the sole argument. The bound uses exact Fraction and integer arithmetic throughout the enclosure. The script asserts both local Hessian compatibility and a nonlocal gap strictly above \(1/50\).
