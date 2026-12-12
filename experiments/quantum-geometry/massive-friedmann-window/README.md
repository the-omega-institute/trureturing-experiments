# Finite-window inverse for the massive Friedmann variation

Use the low-curvature anomaly-supported radiation branch \(a(\eta)>0\), with \(H=a'/a^2\), \(\mathcal H=a'/a\), and \(D=1-2\beta H^2>0\). Work on a fixed compact conformal-time interval \(I=[A_0,B_0]\) in its expanding region. Hold the radiation constant \(A\), Newton coupling \(\kappa=8\pi G\), and the fourth-order adiabatic subtraction convention fixed. For the signed massive list assume the moment and positivity conditions of the [energy variation](https://github.com/the-omega-institute/trureturing-experiments/blob/b4d56d83643ef9595f2594e87c1e267da852d2d1/experiments/quantum-geometry/anomaly-massive-derivative-loss/README.md). In that convention the highest metric derivative in the massive energy variation has coefficient \(3\hbar C_0\mathcal H/a^5\), with \(C_0=\int\rho_{\rm S}(s)s^{-3}ds>0\). Mark the massive contribution by a small positive coefficient \(\epsilon\).

The direct update in the energy variation loses derivatives. Moving the induced third derivative to the equation's left side gives a bounded inverse on this window with specified mixed endpoint data and a specified continuation for the future out state. The inverse is singular as \(\epsilon\to0\) in its higher derivatives. The solution itself approaches the classical first-order solution once its conformal-time translation is fixed.

## The continued linearization

Choose a slightly larger compact time interval within the same smooth branch. Fix a linear extension \(E\) from \(I\) to \(C^k\) perturbations supported in that larger interval, bounded in the \(C^k\) norms for \(k=2,3\) and equal to its input on \(I\). A finite reflected extension with a cutoff in the two collars suffices. For instance the exterior value at distance \(s\) from an endpoint uses \(\sum_{j=1}^4 d_j u(B_0-js)\) at the right and the corresponding reflected values at the left. The coefficients solve \(\sum_j d_j(-j)^l=1\) for \(l=0,1,2,3\). Take the collars short enough to evaluate inside \(I\), with the cutoff equal to one near each endpoint. This matches the first three jets. For smooth compact perturbations use the exact future out state of the continued metric. The stress derivative extends continuously to \(C^3\) data by the highest-derivative formula and its \(C^2\) remainder. A \(C^3\) continued perturbation can be approximated in \(C^3\) by smooth compact perturbations in the larger interval, which identifies this extension of the linearization. The field equation itself is imposed only on \(I\). The response on \(I\) can depend on the choice of future continuation.

The unperturbed constraint is \(H^2-\beta H^4=A^2/a^4\). For the scale-factor variation \(h\), divide its linearization by \(2\mathcal H D/a^3\), the coefficient of \(h'\). Move the third derivative of the stress to the left. With a prescribed normalized forcing \(g\), the equation becomes
\[
 h'+b h-\epsilon\lambda h'''=g+\epsilon R h,\qquad
 b=-2\mathcal H+\frac{2A^2}{a^2\mathcal H D}
     =-\frac{a''}{a'},\qquad
 \lambda=\frac{\kappa\hbar C_0}{2Da^2}>0 .
\]
Here \(R:C^2(I)\to C^0(I)\) is bounded, with the extension applied to its nonlocal term. The second expression for \(b\) follows either by differentiating the constraint using the conformal-time translation \(h=a'\) or by substituting \(A^2/a^4=H^2(1-\beta H^2)\). Put \(h=a' u\). After division by \(a'\), the equation is
\[
 u'-\epsilon\lambda u'''=\tilde g+\epsilon Bu,
 \tag{1}
\]
where \(B\) is the sum of the normalized continued stress remainder and the product terms from differentiating \(a'u\) three times. All these terms are bounded from \(C^2\) to \(C^0\) on \(I\). The forcing can include the first source term from the background vacuum energy.

## Uniform bounds for the principal inverse

Fix \(u(B_0)=0\) and \(u'(A_0)=u'(B_0)=0\). For the principal equation \(u'-\epsilon\lambda u'''=f\), set \(v=u'\). Then
\[
 v-\epsilon\lambda v''=f,\qquad v(A_0)=v(B_0)=0,\qquad
 u(t)=-\int_t^{B_0}v(s)\,ds .
\]
For continuous real \(f\), the Dirichlet problem has a unique \(C^2\) solution. Uniqueness follows from the maximum principle and existence from the linear initial-value solutions by shooting at the second endpoint. Use \(L=B_0-A_0\) and \(d=\sqrt{\epsilon\min_I\lambda}\le L/2\). The maximum principle and the equation give \(\|v\|_\infty\le\|f\|_\infty\) and \(\|v''\|_\infty\le 2d^{-2}\|f\|_\infty\). For any interior point choose a one-sided difference step of length \(d\) within the interval. Taylor's integral formula gives \(\|v'\|_\infty\le3d^{-1}\|f\|_\infty\), with the same bound at the endpoints. Thus the inverse \(S_\epsilon\) satisfies
\[
 \|S_\epsilon f\|_{C^2}\le(L+1+3/d)\|f\|_\infty
\]
for the sum norm of the first three suprema. On the closed \(C^2\) space with the stated homogeneous endpoint conditions, \(u=S_\epsilon\tilde g+\epsilon S_\epsilon Bu\) is a contraction if
\[
 q_\epsilon=\epsilon\|B\|_{C^2\to C^0}(L+1+3/d)<1 .
\]
This holds at sufficiently small positive \(\epsilon\) on each fixed window and extension. The fixed point is \(C^3\) since it solves the principal problem with continuous forcing. The exact solution obeys
\[
 \max\{\|u\|_\infty/L,\|u'\|_\infty,
              d\|u''\|_\infty/3,d^2\|u'''\|_\infty/2\}
 \le \frac{\|\tilde g\|_\infty}{1-q_\epsilon}.
\]
In particular the lower-order but nonlocal stress derivative can be retained with its full bounded norm. This estimate permits an endpoint layer on the scale \(\sqrt\epsilon\).

For a fixed \(C^2\) forcing put \(u_0(t)=-\int_t^{B_0}\tilde g(s)ds\) and \(d_+=\sqrt{\epsilon\max_I\lambda}\). The principal Dirichlet solution \(v_{\rm pr}\) differs from \(\tilde g\) by at most
\[
 \epsilon\max_I\lambda\,\|\tilde g''\|_\infty+
 \|\tilde g\|_\infty
   \bigl(e^{-(t-A_0)/d_+}+e^{-(B_0-t)/d_+}\bigr).
\]
This follows by applying the maximum principle to the two exponential barriers and a constant source bound. Equation (1) changes the principal \(v\) by at most \(q_\epsilon\|\tilde g\|_\infty/(1-q_\epsilon)\). Integrating gives uniform \(O(\sqrt\epsilon)\) convergence of \(u\) to \(u_0\), and the same rate for \(u'\) on fixed compact interior subintervals. For continuous forcing uniform stability and smooth approximation give convergence, with the rate above reserved for \(C^2\) forcing.

One can instead impose \(u'(A_0)=\tilde g(A_0)\), \(u'(B_0)=\tilde g(B_0)\), and \(u(B_0)=0\) for fixed \(C^2\) forcing. The principal error \(v_{\rm pr}-\tilde g\) then vanishes at both ends and its supremum is \(O(\epsilon)\) by the maximum principle. Its second derivative is bounded by the equation. The one-sided Taylor argument gives an \(O(\sqrt\epsilon)\) derivative error, so the principal \(u\) has uniformly bounded \(C^2\) norm. Applying the homogeneous inverse to the correction shows that the full change in \(u'\) and \(u\) is \(O(\epsilon)\) in the supremum norm. These endpoint data select a different finite-window problem.

There is no comparable uniform estimate with both \(v(B_0)=0\) and \(v'(B_0)=0\) for generic forcing. Already for constant \(\lambda\), \(f=1\) and these two terminal jets give \(v=1-\cosh((B_0-t)/\sqrt{\epsilon\lambda})\). Accordingly the finite collar and the endpoint choice are part of the model. Extending a window inverse to the entire radiation ray and deriving a nonlinear solution at finite massive weight require further estimates.

## Replay

Run the Python 3 companion. It solves the principal Dirichlet problem by finite differences at variable \(\lambda\), checks the endpoint-layer rate, and solves an example with bounded nonlocal remainder. It also checks the terminal-jet counterexample. The analytic inverse estimate above applies to the actual continued stress derivative.
