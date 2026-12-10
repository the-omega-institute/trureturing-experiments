# Exponential occupation tails for the coupled lower-shift evolution

The positive lower time shift makes the actual coupled radiation evolution compact. The fixed-band polynomial structure also gives exponential localization in the physical occupation weight, at a scale proportional to the shift. We use this localization to obtain exponential accuracy in the product of shift and cutoff for the zero-padded finite sections.

## Exponential weight and coercivity

Use the actual positive-drift analytic clock, with \(W=1+N_1+N_2\), \(P_M=\mathbf1_{\{N_1+N_2\le M\}}\), and positive shift \(\delta\). On the compact drift interval,
\[
 A_\delta(r)=A(r-i\delta)=C_\delta(r)-i\delta D_\delta(r),
 \qquad D_\delta\ge cW^2.
\]
The full polynomial has fixed Hermite bandwidth four and uniformly bounded normalized matrix \(W^{-1}A_\delta W^{-1}\). Write \(A_{\delta,M}=P_M A_\delta P_M\) in the retained space. The matrix obtained by conjugation with \(e^{\theta W}\) has normalized difference
\[
 \|W^{-1}(e^{\theta W}A_{\delta,M}e^{-\theta W}
                  -A_{\delta,M})W^{-1}\|\le C\theta
 \quad(0\le\theta\le1).
\]
Indeed each entry acquires the factor \(e^{\theta(w_\alpha-w_\beta)}-1\), whose absolute value is at most \(C'\theta\) on the fixed band. The normalized original entries have bounded row and column sums. Choose \(\kappa>0\) sufficiently small that for \(0\le\theta\le\kappa\delta\) the imaginary part of the conjugated generator is bounded above by \(-c\delta W^2/2\) in form sense. The same estimate holds for the time-reversed adjoint generator, since its real part changes sign while its imaginary damping retains its sign. [Actual coupled drift and fixed-shift construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

For \(T=t-s>0\) put \(\ell=\min(T,\delta)\), and ramp \(\theta(r)\) linearly from zero at \(s\) to \(\kappa\delta\) at \(s+\ell\), holding it constant thereafter. For a finite-section solution \(u\), let \(y=e^{\theta(r)W}u\). Its norm derivative obeys
\[
 \frac{d}{dr}\|y\|^2
 \le -c\delta\|Wy\|^2+2\theta'\langle y,Wy\rangle
 \le -\frac{c\delta}{2}\|Wy\|^2+
             \frac{2(\theta')^2}{c\delta}\|y\|^2.
\]
The ramp's scalar error has integral \(2\kappa^2\delta/(c\ell)\). Consequently the zero-padded finite map and its adjoint satisfy
\[
 \|e^{\kappa\delta W}U_{\delta,M}(t,s)\|
 +\|e^{\kappa\delta W}U_{\delta,M}(t,s)^*\|
 \le 2\exp(C\delta/\ell).
\]
The infinite maps obey the same weighted bounds by the fixed-shift strong convergence and closedness of the exponential weight. For the adjoint one may equivalently pass to the strong variational limit for the reverse generator. In particular for \(T\ge\delta\) there is a uniform \(C_0\) bounding both weighted maps for every sufficiently small shift. The input and output tails above occupation \(L\) therefore have norm bounded by \(C_0 e^{-\kappa\delta(L+2)}\). The zero padding on the omitted occupation space is used in all operator norm statements.

## Exponentially accurate finite sections

The smoothed diagonal-shift argument uses \(Q_M=f(W/(M+1))\), where \(f=1\) below \(1/3\), \(f=0\) above \(2/3\), and \(0\le f\le1\). The normalized commutator satisfies
\[
 \|W^{-1}[Q_M,A_\delta]W^{-1}\|\le C/(M+1).
\]
Its input occupations are confined to \(W\ge (M+1)/3-4\). Indeed the diagonal difference is zero when both connected weights lie in the constant region of \(f\).

First take initial states \(\psi=P_{\lfloor M/4\rfloor}\psi\) and \(M\) sufficiently large. For the infinite shifted solution \(u_\delta\), the constant exponential weight \(\theta=\kappa\delta\) gives
\[
 \sup_r\|e^{\theta W}u_\delta(r)\|^2+
       c\delta\int_s^t\|W e^{\theta W}u_\delta(r)\|^2\,dr
       \le 2 e^{2\theta(1+\lfloor M/4\rfloor)}\|\psi\|^2 .
\]
To justify this estimate, apply the finite-section conjugated energy inequality to the same initial vector for sufficiently large retained sections. Take their strong limit at each target. Fatou's inequality, first for finite projections of the weighted vectors and then for the time integrals of their squared norms, passes both bounds to the infinite solution with the displayed constant. All use the same fixed weight over the entire time interval.

The smoothed finite-section error \(e=Q_Mu_\delta-U_{\delta,M}Q_M\psi\) has zero initial value. By the commutator support, its forcing \(F=[Q_M,A_\delta]u_\delta\) satisfies
\[
 \|W^{-1}F\|
 \le \frac{C e^{-\theta((M+1)/3-4)}}{M+1}
                          \|W e^{\theta W} u_\delta\|.
\]
The finite weighted energy comparison
\[
 \frac{d}{dr}\|e\|^2
 \le -c\delta\|We\|^2+\frac{\|W^{-1}F\|^2}{c\delta}
\]
gives the endpoint bound
\[
 \|e(t)\|\le \frac{C e^{-c_1\delta M}}{\delta(M+1)}\|\psi\|.
\]
Here \(c_1>0\) may be chosen uniformly, because the normalized input support \(M/4\) lies a distance proportional to \(M\) below the transition at \((M+1)/3-4\). The terminal tail \((1-Q_M)u_\delta(t)\) has the same exponential bound without the denominator, by the constant-weight estimate. Also \(Q_M\psi=\psi\) for sufficiently large \(M\). Thus the difference of zero-padded finite and infinite propagations on the low initial sector is bounded by \(C(1+1/(\delta(M+1)))e^{-c_1\delta M}\).

On its orthogonal high initial sector the two maps separately have norm at most \(C_0 e^{-\kappa\delta\lfloor M/4\rfloor}\), by the reverse exponential weight estimate for \(T\ge\delta\). Combining the two sectors yields, for \(\delta(M+1)\ge1\), an exponential bound without the denominator. When \(\delta(M+1)<1\), the trivial norm bound of two from contractivity is controlled by increasing the prefactor of the same exponential. The finitely many smaller section indices can be included by increasing this prefactor. Therefore for all \(M\), all sufficiently small positive shifts, and the stated positive durations,
\[
 \boxed{\|U_{\delta,M}(t,s)-U_\delta(t,s)\|
           \le C_2 e^{-c_2\delta(M+1)},\qquad t-s\ge\delta .}
\]
The constants are uniform on the compact drift interval. This controls the finite approximation to the infinite shifted map. The real mixed-orbit operator still has essential norm one, so the real boundary limit on that interval has a different norm topology.

## Schatten consequences

For fixed \(T>0\) the previous occupation-volume estimate gives \(s_k(U_{\delta,M}),s_k(U_\delta)\le e^{-c\delta T k}\). Their difference \(B\) has \(s_{2k-1}(B)\le2e^{-c\delta Tk}\), as well as the exponential norm estimate above. Combining the two bounds by the geometric mean gives
\[
  s_{2k-1}(B)^p\le (2C_2)^{p/2}
       \exp[-pc_2\delta(M+1)/2]\,e^{-pc\delta T k/2}
\]
for every \(p>0\). Sum over odd and even indices, using decreasing singular values, to obtain
\[
 \sum_{k\ge1}s_k(B)^p
 \le \frac{2(2C_2)^{p/2} e^{-pc_2\delta(M+1)/2}}
                    {e^{pc\delta T/2}-1}.
\]
For fixed positive duration this gives sufficient joint Schatten convergence whenever \(\delta(M+1)/|\log\delta|\to\infty\) as \(\delta\downarrow0\). The fixed-input real limit along such schedules is the actual forward contraction. [Coupled shifted singular values](https://github.com/the-omega-institute/trureturing-experiments/blob/524462bdec0145d83d24ba241ebf3747f887aa43/experiments/quantum-geometry/radiation-coupled-shift-singular-values/README.md)

## Replay

The companion numerical fixture uses a finite Hermitian nearest-neighbor polynomial matrix and a quadratic damping weight. It checks the normalized coercivity after exponential conjugation, the two weighted end norms and section operator differences at three shifts and three cutoffs. The estimates for the actual quartic use the exact finite-band and drift hypotheses above.
