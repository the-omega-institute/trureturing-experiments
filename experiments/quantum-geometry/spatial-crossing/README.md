# Finite Sobolev loss across a spatially varying cold crossing

A cold three-field transport system on a circle has finite Sobolev loss when its scalar and material speeds cross along a common time slice, even with spatially varying coefficients. A dyadic change of variables cancels the differentiated scalar forcing outside the crossing window of each band. Frequency-localized commutator estimates control the transfer between bands. [Time-dependent Fourier model](https://github.com/the-omega-institute/trureturing-experiments/tree/d6ffdaf9425542dd6bf15d297af811dc30a4f3cb/experiments/quantum-geometry/drift-crossing) · [Research issue #1874](https://github.com/the-omega-institute/trureturing-experiments/issues/1874)

## Model and estimate

On the compact slab \([-T,T]\times\mathbb T\), let all coefficients be smooth, with \(a,b,c\) real and
\[
 a-b=t c(t,x),\qquad \inf_{t,x}|c(t,x)|>0.
\]
Consider
\[
 (\partial_t+a\partial_x)s=\beta d,\qquad
 (\partial_t+b\partial_x)\nu=F\partial_x s,\qquad
 (\partial_t+b\partial_x)d=-D\nu .
\]
There is a fixed \(L<\infty\) depending on the coefficient bounds and the slab, such that for every real \(r\) and every smooth solution \(u=(s,\nu,d)\),
\[
 \|u(t)\|_{H^r}\le C_r\|u(t_0)\|_{H^{r+L}}
 \qquad(t,t_0\in[-T,T]).
\]
Every smooth datum at any \(t_0\) admits a unique smooth solution on the slab. The loss is a result for the common transversal crossing in this model. For background and other types of weakly hyperbolic estimates, see the symmetrization approach in the following primary reference. [Colombini, Nishitani and Rauch](https://arxiv.org/abs/1508.03945)

## An energy per dyadic band

Use smooth Fourier projections \(P_j\), \(j\ge0\), resolving the identity with finite overlap, with \(\lambda_j=2^j\) and real cutoff symbols supported at frequency scale \(\lambda_j\). The zero mode belongs to the lowest band. Put \(u_j=P_j u\), \(\delta_j=\lambda_j^{-1/3}\), and \(\tau_j(t)=\max(|t|,\delta_j)\). The functions \(\tau_j\) are Lipschitz in time, sufficient for the energy estimates almost everywhere. Write \(L_\alpha=\partial_t+\alpha\partial_x\), and form the weighted unknowns
\[
 S_j=s_j,\qquad W_j=\tau_j^2 c\,\nu_j+tF s_j,\qquad B_j=\tau_j d_j .
\]
Let \(E_j\) be the square root of the sum of their squared \(L^2\) norms. The weights are invertible, with \(\|u_j\|_2\le C\lambda_j^{2/3}E_j\) and \(E_j\le C\|u_j\|_2\).

Ignore the projection errors first. The differentiated scalar forcing in the \(L_b W_j\) row has coefficient
\[
 \tau_j^2 cF - tF(a-b)=(\tau_j^2-t^2)cF .
\]
Thus it vanishes when \(|t|\ge\delta_j\). When \(|t|\le\delta_j\), the Fourier support of \(S_j\) bounds its contribution in \(L^2\) by \(C\delta_j^2\lambda_j\|S_j\|_2=C\tau_j^{-1}\|S_j\|_2\). The coefficient of \(W_j\) in that row is \(2\dot\tau_j/\tau_j+L_b c/c\); the other contributions are
\[
 \left(F+tL_bF-\left(2\dot\tau_j/\tau_j+L_bc/c\right)tF\right) S_j
     +(t/\tau_j)F\beta B_j .
\]
The \(L_a S_j\) row has coefficient \(\beta/\tau_j\) on \(B_j\). The \(L_b B_j\) row has coefficients \(\dot\tau_j/\tau_j\) on \(B_j\), \(-D/(\tau_j c)\) on \(W_j\), and \(DtF/(\tau_j c)\) on \(S_j\). These coefficients have bound \(C(1+\tau_j^{-1})\), using \(|t|\le\tau_j\) and \(|\dot\tau_j|\le1\). Integration by parts in the three scalar transport energies involves only the bounded spatial derivatives of \(a,b\). Consequently the direct growth of \(E_j\) has coefficient \(C_0+C_1/\tau_j\), independent of \(j\).

## Projection errors and accumulated growth

For any smooth time-dependent multiplier \(f\), the following estimates hold uniformly in time, with \(C_N\) depending on finitely many derivatives of \(f\):
\[
 \|[P_j,f]u_\ell\|_2
    \le C_N \lambda_\ell^{-1}2^{-N|j-\ell|}\|u_\ell\|_2,\qquad
 \|[P_j,f]\partial_x u_\ell\|_2
    \le C_N 2^{-N|j-\ell|}\|u_\ell\|_2 .
\]
Indeed, in Fourier space the commutator coefficient between input frequency \(m\) and output frequency \(k\) is \((p_j(k)-p_j(m))\widehat f(k-m)\). At comparable bands the difference is bounded by \(C\lambda_j^{-1}|k-m|\), and the Fourier series of a smooth \(f\) has summable first moment. At widely separated bands the multiplier factor can be nonzero only if the frequency difference has size at least a fixed fraction of \(\max(\lambda_j,\lambda_\ell)\). Arbitrarily rapid Fourier tail bounds give the displayed estimate once the bands are separated. The derivative costs at most \(C\lambda_\ell\).

The errors in the projected \(s,\nu,d\) rows are combinations of these commutators. In the weighted rows they enter with coefficients \(1\) and \(tF\) from the \(s\) row, \(\tau_j^2c\) from the \(\nu\) row, and \(\tau_j\) from the \(d\) row. The transport commutator in the \(\nu\) row has band factor \((\tau_j/\tau_\ell)^2\), and that in the \(d\) row has factor \(\tau_j/\tau_\ell\). The source commutators in the \(s\) and \(d\) rows cost at most \(\lambda_\ell^{-1}\tau_\ell^{-1}\) and \(\lambda_\ell^{-1}\tau_j\tau_\ell^{-2}\), respectively. The derivative commutator of \(F\partial_x s\) is multiplied by the bounded factor \(\tau_j^2 c\). All these factors can be absorbed in arbitrary off-band decay, since \(\tau_\ell^{-1}\le\lambda_\ell^{1/3}\) and \(\tau_j/\tau_\ell\le 2^{|j-\ell|/3}\). Combining the terms gives
\[
 E_j'(t)\le (C_0+C_1/\tau_j)E_j(t)
              + C_N\sum_{\ell\ge0}2^{-N|j-\ell|}E_\ell(t).
\]
At a zero of a norm this bound holds for the upper norm derivative, by the equation or by regularizing the norm.

Let \(A_j(t)=\int_{t_0}^t(C_0+C_1/\tau_j)\,du\) for forward time. Over the slab one has \(A_j\le C+Lj\log 2\) for some \(L\). Also \(|A_j-A_\ell|\le C|j-\ell|\), because \(\int_0^T[\max(t,\delta)]^{-1}dt\) is a Lipschitz function of \(\log\delta\) with derivative bounded in magnitude by one. The off-band kernel for \(e^{-A_j}E_j\) therefore still decays at an arbitrarily prescribed rate in \(|j-\ell|\). Multiplication by \(2^{(r+L+2/3)j}\) changes it by at most another fixed exponential in the band difference. The resulting convolution kernel is summable. The \(\ell^2\) Grönwall estimate for the renormalized weighted norms, followed by undoing \(e^{-A_j}\) and the mode scaling, gives the asserted Sobolev estimate after increasing \(L\) to include \(2/3\). Reversing time gives the same estimate in the opposite direction.

## Smooth Cauchy solutions

For existence, add a common viscosity \(\epsilon\partial_x^2\) to the three equations and start with smooth data. For fixed positive \(\epsilon\) this is a linear uniformly parabolic system with smooth coefficients on the compact circle. Projection commutes with this viscosity. In the \(W_j\) row the difference between the transformed viscosity and \(\epsilon\partial_x^2 W_j\) consists of first and zeroth spatial derivatives arising from \(\tau_j^2 c\) and \(tF\). Substituting \(\tau_j^2\nu_j=(W_j-tF S_j)/c\) shows that all these coefficients are bounded independently of \(j\). The first-derivative terms absorb into half the summed negative viscous energies, with a bounded \(O(\epsilon)E_j^2\) remainder. Thus the estimates hold for \(0<\epsilon\le1\) with the same finite loss, after adjusting the constant part of the growth coefficient.

Uniform bounds at every Sobolev order and the equations give uniform time derivative bounds in all lower spatial orders. Compactness on the circle yields a limit along \(\epsilon\to0\) in \(C^0_t H^r_x\) for every finite \(r\), after a diagonal extraction. It solves the original equations, and smoothness follows by time differentiation. The estimate gives uniqueness. Starting at an interior slice and reversing time on the left constructs the full solution.

## A noncharacteristic crossing graph

The proof also applies on slices parallel to a smooth crossing graph \(t=T_\times(x)\). Assume \(a-b=(t-T_\times(x))c\) with \(|c|\) uniformly positive in a compact tubular slab and both
\[
 A=1-aT_\times'(x)>0,\qquad B=1-bT_\times'(x)>0
\]
bounded away from zero. These are the transversality conditions for the scalar and material time rows in the new clock \(\theta=t-T_\times(x)\). Their normalized transport speeds are \(\widetilde a=a/A\) and \(\widetilde b=b/B\), with difference \(\theta c/(AB)\). The original forcing derivative becomes
\(\partial_x-T_\times'\partial_\theta\) in the new chart. The scalar equation replaces \(\partial_\theta s\) by \(-\widetilde a\,\partial_x s+(\beta/A)d\). The velocity row therefore has derivative coefficient \(\widetilde F=F/(AB)\) and one additional smooth multiplication term \(-F T_\times'\beta\,d/(AB)\). Its weighted direct contribution is \(O(\tau_j)\|B_j\|_2\), and its projection commutator obeys the same earlier bounds for multiplication by a smooth coefficient. The density row keeps its original form with \(D\) replaced by \(D/B\). Thus the estimate and smooth existence apply in \(\theta\) on the tubular slab.

These results use a uniformly transversal crossing hypothesis in the stated effective transport equations. The corresponding microlocal reduction and subsidiary constraints in the full cold Einstein–æther–dust system remain open.

## Replay

The standard-library replay checks the exact pressureless cancellation with nonconstant coefficient jets and compares a spatially varying Fourier-Galerkin fixture across two truncations. The dyadic estimate and viscosity argument give the continuum result.

~~~sh
python3 -B ch39-spatial-crossing.py
~~~
