# A unique periodic viscosity trace and its forced corner

In the exact marked ADM radiation constraint, fix the flat planar momentum slice with amplitude \(\delta\ge0\) and background \(X=(N/(ah))^2>0\). The momentum is longitudinal and has zero circulation. The fixed material density gives the exact scalar trace equation derived for this slice in the admissibility analysis. Write \(y=-T/\Pi_*>0\), \(c(\theta)=\delta\cos\theta\), and let \(u\in[0,1)\) be the fluid speed squared. Then
\[
 y^2=c^2+R(z),\qquad
 R(z)=9(1+u/3)(1-u)^{-1/3},\qquad
 z=u(1-u)^{-2/3}=\tfrac X{36}(y'+\delta\sin\theta)^2 .
\]
We prove a unique periodic viscosity solution of the negative-trace equation in a proper Hamilton-Jacobi form at every \(\delta\) and \(X>0\). For \(\delta>0\) it is smooth on each open half-cycle, with only one possible corner per period. The corner occurs whenever the reflection-point Hessian discriminant is negative. It gives a Lipschitz trace satisfying the exact constraint almost everywhere. Whether such a weak trace belongs to a physical solution of the full ADM system is open. [Admissibility analysis](https://github.com/the-omega-institute/trureturing-experiments/pull/2398) · [Viscosity trace question](https://github.com/the-omega-institute/trureturing-experiments/issues/2399)

## Proper equation and comparison

Let \(w=c-y\). Since \(w'=-(y'+\delta\sin\theta)\), define
\[
 H(p)=R(Xp^2/36),\qquad
 G(y)=
 \begin{cases}y^2,&y\ge3,\\6y-9,&y<3.\end{cases}
\]
The viscosity equation on the circle is
\[
             F(\theta,w,w')=H(w')+c^2-G(c-w)=0 .
\]
The extension \(G\) is continuously differentiable, with derivative at least 6. Thus
\(F(\theta,w_2,p)-F(\theta,w_1,p)\ge6(w_2-w_1)\) for \(w_2\ge w_1\).
The Hamiltonian is even, with \(H(0)=9\), and strictly increases with \(|p|\). It is coercive, as is clear on setting \(\lambda=(1-u)^{-1/3}\ge1\):
\[
               z=\lambda^2-\lambda^{-1},\qquad R(z)=12\lambda-3\lambda^{-2}.
\]
In particular \(H(p)\ge2\sqrt X|p|-3\). This equation agrees with the exact trace constraint when \(y\ge3\).

For comparison, let \(a,b\) be bounded continuous periodic viscosity sub- and supersolutions respectively. If \(\max(a-b)>0\), maximize \(a(\theta)-b(\eta)-d(\theta,\eta)^2/(2\varepsilon)\), where \(d\) is circular distance. As \(\varepsilon\to0\), the maximizing points coalesce and the difference in their values stays bounded below by the positive maximum. For small \(\varepsilon\), use a common local angular lift so the two test derivatives agree. The common \(H\) term cancels upon subtracting the two viscosity inequalities. On the bounded ranges of \(a,b\), the dependence of \(c^2-G(c-w)\) on position is uniformly continuous. Hence the strict properness bound gives \(6(a(\theta)-b(\eta))\le o(1)\), a contradiction. This proves comparison and thus uniqueness. [Viscosity comparison framework](https://doi.org/10.1090/S0273-0979-1992-00266-5)

Two explicit barriers are
\[
 m=-\delta-\sqrt{9+\delta^2},\qquad
 w_*(\theta)=c(\theta)-\sqrt{9+c(\theta)^2}.
\]
The constant \(m\) has \(F(\theta,m,0)\le0\) and the smooth upper profile has \(F(\theta,w_*,w_*')=H(w_*')-9\ge0\). Consequently any viscosity solution lies between these two functions. In this band \(y=c-w\ge\sqrt{9+c^2}\ge3\), so the extension in \(G\) is inactive. The negative trace is physical in the algebraic sense and the energy bound from the exact slice applies.

## Construction on the half-cycle

For \(\delta=0\), \(w=-3\) solves the equation. Suppose henceforth \(\delta>0\). In the variable \(s=\pi-\theta\in[0,\pi]\), the upper profile \(b_*(s)=w_*(\pi-s)\) is strictly increasing in the interior. Define \(c_s=\delta\cos(\pi-s)\) and solve the initial value problem
\[
 b(0)=m,\qquad
 b'(s)=H_+^{-1}\big(\max\{9,G(c_s-b(s))-c_s^2\}\big),
\]
where \(H_+^{-1}\) is the inverse of \(H\) on \(p\ge0\).
The right-hand side is continuous and nonincreasing in \(b\). Local existence follows from Peano's theorem and uniqueness from the differential inequality on the square of the difference of two solutions. The solution is nondecreasing. The upper profile \(b_*\) is a supersolution of this initial value problem because the right-hand side vanishes there and \(b_*'\ge0\). Comparison follows by differentiating the squared positive part of \(b-b_*\). Thus \(m\le b\le b_*\), the right-hand side is bounded on this band, and the solution extends throughout the half-cycle.

For \(0<s<\pi\), one has \(b<b_*\). An interior contact would be a minimum of \(b_*-b\) with derivative \(b_*'>0\), because the right-hand side for \(b\) vanishes at contact. This contradicts differentiability at that minimum. Therefore \(b'>0\) in the interior. The inverse \(H_+^{-1}\) is smooth above 9, so \(b\) is smooth on the open half-cycle.

Return to \(\theta\in[0,\pi]\) and extend \(w(\theta)=b(\pi-\theta)\) by even reflection to the circle. It solves \(F=0\) classically on the open half-cycles. At \(\theta=\pi\) its derivative is zero and it is continuously differentiable across the reflection. At \(\theta=0\) it may have a downward corner. If the endpoint derivative is zero, the equation holds classically there in \(C^1\). If it is nonzero, the slopes of smooth tests from above at the corner lie between the two one-sided slopes, and any smooth test from below is impossible. The first subsolution inequality follows because \(H\) is even and increasing with the absolute derivative. Thus the reflected function is a viscosity solution, and comparison identifies it as the unique one. It is even, smooth and strictly decreasing on \((0,\pi)\), continuously differentiable at \(\pi\), and Lipschitz on the whole circle. A global Lipschitz bound follows from \(y\le \sqrt{9+\delta^2}+2\delta\) and \(H(w')\ge2\sqrt X|w'|-3\). The bound is
\[
     \operatorname{Lip}(w)\le
          \frac{(\sqrt{9+\delta^2}+2\delta)^2+3}{2\sqrt X}.
\]
At all differentiability points the exact equation holds. In particular every regular even negative-trace solution is this viscosity solution, because it obeys \(y\ge3\) and hence solves the same proper equation.

## The forbidden Hessian range forces a corner

Write \(y_0=\sqrt{9+\delta^2}\), \(t=\delta/y_0\). If
\[
                         X>\frac{3}{2t(1-t)}
\]
the viscosity trace has a nonzero slope jump at \(\theta=0\). To prove this, suppose \(w(0)=w_*(0)\). On the open half-cycle set \(g=w_*-w>0\). The assumption gives \(g(0)=0\), and the one-sided derivative equation gives
\[
 g'=w_*' + H_+^{-1}(9+2\sqrt{9+c^2}\,g+g^2).
\]
As \(\theta\downarrow0\), put \(B=\delta(1-t)>0\) and \(C=\sqrt{12y_0/X}\). The small-derivative expansion \(H(p)=9+Xp^2/6+O(p^4)\) and \(w_*'=-B\theta+O(\theta^3)\) imply
\[
            g'=-B\theta+(C+o(1))\sqrt g+O(\theta^3).
\]
Since \(w_*'\le0\), we have \(g'\le C_1\sqrt g\) for some finite \(C_1\) on a small positive interval. Integrating the derivative of \(\sqrt g\), which is well defined in the interior with continuous zero limit at zero, gives \(g=O(\theta^2)\).

Now put \(v=g/\theta^2\), a bounded nonnegative function. The preceding equation yields
\[
             \theta v'=-B+C\sqrt v-2v+o(1).
\]
The maximum of the right-hand quadratic expression in \(\sqrt v\) before the \(o(1)\) term is \(C^2/8-B<0\), by the forbidden-range inequality. Hence \(v'\le-\kappa/\theta\) for some \(\kappa>0\) near zero. Integrating toward zero forces \(v\) to become unbounded, a contradiction. We conclude \(w(0)<w_*(0)\). The one-sided slope magnitude is then the strictly positive value
\[
             H_+^{-1}\!\big((\delta-w(0))^2-\delta^2\big).
\]
Even reflection makes the left and right slopes opposites. This proves the forced corner exactly in the open forbidden Hessian range. Other parameters may permit a smoother trace and are not classified by this sufficient corner criterion.

## A monotone periodic discretization

On the half-cycle use grid \(s_i=ih\), \(h=\pi/M\). Starting from \(b_0=m\), solve the implicit one-step equation
\[
    H((b_i-b_{i-1})/h)+c_i^2-G(c_i-b_i)=0,\qquad
    c_i=\delta\cos(\pi-s_i),
\]
with \(b_{i-1}\le b_i\le b_*(s_i)\). The scalar residual is strictly increasing on this interval and has opposite weak signs at the endpoints, so the unique value exists. Equivalently use the inverse formula with \(b_i-b_{i-1}=h\,H_+^{-1}(\cdots)\). Reflect these grid values to the whole periodic circle. They satisfy the monotone Godunov equation with gradient argument \(\max(0,(w_i-w_{i-1})/h,(w_i-w_{i+1})/h)\), including the minimum and maximum nodes. The bound \(H((b_i-b_{i-1})/h)\le(\sqrt{9+\delta^2}+2\delta)^2\) provides the same uniform Lipschitz estimate.

Piecewise linear interpolants have uniformly bounded values and slopes. On any uniformly convergent subsequence the discrete inverse relation converges to the initial value problem in integral form. Indeed the right-hand side is uniformly continuous on the compact barrier band and the implicit step is a Riemann-sum factor. The unique half-cycle solution then identifies every cluster point. Thus there is uniform convergence on the circle along the full mesh sequence, without a smoothness assumption at the maximum.

## Replay

    python3 -B ch39-radiation-exact-viscosity-trace.py

The standard-library replay uses \(\lambda=1+k\) with \(k\ge0\) to compute \(z\) and \(R(z)\) through the exact constitutive law. A scalar bisection in \(k\) performs the implicit step, using \(b_i=c_i-\sqrt{c_i^2+R(z)}\). In an ordinary fixture \(X=1,\delta=1/2\), the end-slope estimate tends toward zero. At \(X=9/2,\delta=\sqrt3\), the fourth-derivative resonance from the classical trace analysis still applies to a continuously connected classical branch. The grid also has a vanishing estimated slope there. At the forbidden fixture \(X=10,\delta=\sqrt3\), the largest mesh \(M=4096\) gives endpoint gap about \(0.01384425\) and slope magnitude about \(0.24045514\), consistent with the analytic corner. Its shared-grid refinement difference is about \(1.76\times10^{-4}\); the numerical implicit-step residual is below \(3\times10^{-12}\). The analytic construction and convergence argument establish the viscosity solution, while the replay checks the discrete observables.
