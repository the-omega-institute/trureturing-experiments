# Quantitative equal-mass cubic phase gaps

At strict staggered CFL the equal-mass scalar phases satisfy a global contraction bound relative to the massless TT phase. This gives explicit lower bounds on the finite-time geometric-sum denominators. The sharp small-output mixed-sign constant equals the global bound when the mass and the remaining CFL margin are equal. [Research issue #1487](https://github.com/the-omega-institute/trureturing-experiments/issues/1487) · [Equal-mass cubic phases](../staggered-massive-cubic/README.md)

## Global contraction

Use time step \(\tau\), spatial steps \(a_i\), \(c_i=(\tau/a_i)^2>0\), \(C=\sum_i c_i\), \(M=(\tau m/2)^2>0\), and \(L=1-C-M>0\). Spatial arguments \(p,k\) are step angles modulo \(2\pi\). Put
\[
 E(p)=2\arcsin\sqrt{M+\sum_i c_i\sin^2(p_i/2)},\qquad
 G(k)=2\arcsin\sqrt{\sum_i c_i\sin^2(k_i/2)},\qquad
 \nu=\sqrt{1-\frac{4LM}{L+M}}.
\]
The three angles \(E(p),E(k-p),G(k)\) are the spherical distances \(AB,BD,AD\) for
\[
 U_\pm(p)=\bigl(\sqrt L,\ \pm\sqrt M,\ (\sqrt{c_i}\cos p_i,\sqrt{c_i}\sin p_i)_i\bigr),
 \quad A=U_+(0),\quad B=U_-(p),\quad D=U_+(k).
\]
The two same-sign endpoints lie in the perpendicular space to the unit vector
\[
 w=\frac{(-\sqrt M,\sqrt L,0,\ldots,0)}{\sqrt{L+M}} .
\]
The middle vector satisfies \(B\cdot w=-2\sqrt{LM/(L+M)}\), so its projection into \(w^\perp\) has norm \(\nu<1\). This bounds its projection into any great-circle plane within \(w^\perp\).

For unit-speed great-circle position \(V(t)\) in such a plane write \(B\cdot V(t)=r\cos(t-t_0)\), where \(0\le r\le\nu\). The angle \(\theta(t)=\arccos(B\cdot V(t))\) satisfies
\[
 |\theta'(t)|=\frac{r|\sin(t-t_0)|}{\sqrt{1-r^2\cos^2(t-t_0)}}\le r\le\nu .
\]
Integrating on the shorter arcs \(A\to D\) and \(A\to-D\) gives
\[
 |E(p)-E(k-p)|\le\nu G(k),\qquad
 |E(p)+E(k-p)-\pi|\le\nu(\pi-G(k)).
\]
At \(k=0\), the first bound is immediate. For the second, join \(A\) to \(-A\) along any great semicircle in \(w^\perp\). On every positive-length arc the integrated bound is strict. Since \(0<\nu<1\), equality in the derivative bound can occur only when \(r=\nu\) and the cosine vanishes.

## All signed time-step denominators

Write \(g=G(k)\) and let \(d(\delta)\) be the distance from a signed phase \(\delta\) to \(2\pi\mathbb Z\). When the scalar signs differ and \(k\ne0\), the absolute phase is between \((1-\nu)g\) and \((1+\nu)g\). Since \(g<\pi\), the distance to the adjacent multiple of \(2\pi\) is also at least \((1-\nu)g\).

For equal scalar signs take their sum positive by overall sign reversal and write \(E(p)+E(k-p)=\pi+r\). The quantity \(s=\pi-g\) is positive and \(|r|\le\nu s\). Subtracting \(g\) gives a phase in \([(1-\nu)s,(1+\nu)s]\). Adding \(g\) gives \(2\pi-(s-r)\), with \(s-r\) in the same interval. Both cases give the lower bound \((1-\nu)s\) on the distance to \(2\pi\mathbb Z\).

Thus with \(\ell=(1-\nu)g\) for mixed scalar signs and \(\ell=(1-\nu)(\pi-g)\) for equal scalar signs,
\[
 |1-e^{i\delta}|=2\sin(d(\delta)/2)\ge 2\sin(\ell/2)\ge 2\ell/\pi.
\]
In particular \(\bigl|\sum_{j=0}^{N-1}e^{ij\delta}\bigr|\le\min\{N,1/\sin(\ell/2)\}\) for \(\ell>0\). Equal scalar signs have a uniform positive gap at fixed parameters because \(g\le2\arcsin\sqrt C<\pi\). The mixed-sign estimate allows the small-output denominator to shrink linearly with \(g\). These are free dispersion estimates used in the finite-box first-order sums. Infinite-volume interacting evolution remains open.

## Sharp small-output mixed-sign constant

Let \(t_i=\sin^2(p_i/2)\), \(t=C^{-1}\sum_i c_i t_i\), \(x=M+Ct\), and \(Y=M+C=1-L\). In units with continuum light speed one, the scalar group velocity in physical directions is \((a_i\partial_{p_i}E/\tau)_i\). Its square is
\[
 |v|^2=\frac{\sum_i c_i t_i(1-t_i)}{x(1-x)}
       \le\frac{Ct(1-t)}{x(1-x)} .
\]
The concavity inequality is sharp at fixed \(t\) exactly when all \(t_i=t\). The reciprocal of the upper bound for \(0<t<1\), with \(A_0=M(1-M)\) and \(A_1=Y(1-Y)\), is
\[
 \frac{x(1-x)}{Ct(1-t)}
   =C+\frac{A_0}{Ct}+\frac{A_1}{C(1-t)} .
\]
The endpoint speeds are zero. The minimum reciprocal occurs at \(t_*=\sqrt{A_0}/(\sqrt{A_0}+\sqrt{A_1})\) by Cauchy–Schwarz, giving
\[
 V_{\max}=\left[C+\frac{(\sqrt{A_0}+\sqrt{A_1})^2}{C}\right]^{-1/2}.
\]
For physical output momentum \(q_i=k_i/a_i\), the massless phase obeys \(G(k)=\tau|q|+O(|q|^3)\). The scalar phase is smooth since \(0<M\le x\le Y<1\), and its first-order change is \(\tau v\cdot q\). Therefore the small-output maximum of \(|E(p)-E(k-p)|/G(k)\) tends to \(V_{\max}\). It is attained in the limit by choosing a group-velocity-maximizing \(p\) and a physical output direction parallel to \(v\).

For comparison write \(S=L+M=1-C\), \(P=LM\), and \(R=\sqrt{P(C+P)}\). Then \(V_{\max}^2=C/(C+2P+2R)\) and \(\nu^2=1-4P/S\). The inequality \(V_{\max}^2\le\nu^2\) reduces to \(S-2P\ge2R\), since \(1-V_{\max}^2=2P/(P+R)\). Both sides are nonnegative and
\[
 (S-2P)^2-4R^2=(L-M)^2 .
\]
Equality holds exactly at \(L=M\). There \(t_*=1/2\) and \(V_{\max}^2=\nu^2=C\). Take \(p_i=\pi/2\) and equal small angular increments \(k_i\). Their physical direction is proportional to \((\sqrt{c_i})_i\), which is isotropic when the spatial steps agree. In the asymmetric case \(V_{\max}<\nu\). The folded ratio at small output momentum is instead controlled by its continuous limit at \(k=0\). Its maximum over \(p\) there is \(1-(4/\pi)\arcsin\sqrt{\min(M,L)}<\nu\), from the extreme scalar phases and the strict arc bound.

## Exact replay

The period-four scan uses rational dot products of the three unit vectors to check the norm of the projection of \(B\) onto the \(A,D\) plane. An exact phase fixture at \(C=1/4,M=1/4,L=1/2\), \(p=0\) and all-Nyquist \(k\), gives \((E(p),E(k-p),G(k))=(\pi/3,\pi/2,\pi/3)\). The mixed and equal scalar sign phase distances are evaluated in units of \(\pi\).

An asymmetric choice \(M=1/10,L=1/5,C=7/10\) gives \(t_*=3/7\), \(V_{\max}^2=5/7\), and \(\nu^2=11/15\). The symmetric sequence takes \(M=L=1/8\), \(C=3/4\), \(p_i=\pi/2\), and \(k_i=2\arctan r\) with positive rational \(r\) decreasing to zero. The ratio is \(\arcsin(C\sin k_i)/(2\arcsin(\sqrt C\sin(k_i/2)))\). The elementary integral bounds \(z\le\arcsin z\le z/\sqrt{1-z^2}\) give rational enclosures for its square. At \(r=1/2048\), the squared ratio lies within \(10^{-6}\) of \(3/4\).

~~~sh
python3 ch39-massive-cubic-gap.py
~~~
