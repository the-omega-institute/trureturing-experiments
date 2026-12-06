# Point samples for the exit velocity of a vacuum plane wave

Run `python3 ch39-curvature-sampling-velocity.py` from this directory. The replay uses only standard-library rational arithmetic. It checks representative gap masses and encloses exit velocities of a smooth profile and its negative.

## Curvature model and error

Fix a marked Brinkmann coordinate \(u\in[0,1]\) and the plus polarization with profile \(H(u,x,y)=K(u)(x^2-y^2)\). The transverse Hessian has trace zero, so the corresponding plane-wave metric is vacuum. The transverse Jacobi component obeys \(X_K''=K X_K,\ X_K(0)=1,\ X_K'(0)=0\). The target is \(V(K)=X_K'(1)\), the exiting relative velocity with respect to \(u\) in the chosen screen direction. Admissible \(K\) belong to \(C_c^\infty(0,1)\), with \(\|K\|_\infty\le M\) and Lipschitz constant at most \(L\), where \(0<M\le1\) and \(L>0\) are fixed. A deterministic rule receives exact values of \(K\) at up to \(n\) coordinate points, which may depend on earlier readings. The worst-case error is absolute error in this target. The hypotheses build on the finite-reading obstructions and the continuum memory equation. [Full-window obstruction #959](https://github.com/the-omega-institute/trureturing-experiments/pull/959) · [Finite curvature readings #964](https://github.com/the-omega-institute/trureturing-experiments/pull/964) · [Zhang et al., Brinkmann geodesics](https://arxiv.org/abs/1704.05997)

Let \(e_n\) be the infimum of the worst-case error over all these rules. For \(n\ge1\), put \(g=1-M/2\) and define \(\Phi\) for \(h\ge0\) by
\[
\Phi(h)=
\begin{cases}
Lh^2/4,&h\le 2M/L,\\
Mh-M^2/L,&h\ge 2M/L.
\end{cases}
\]
Then
\[
(1-M/4)(n+1)\Phi\!\left(\frac1{n+1}\right)
\ \le\ e_n\ \le\
\frac{1+M/2}{g^2}\frac{L}{4n}.
\]
For fixed positive \(L,M\) these bounds give worst-case error \(\Theta(n^{-1})\), hence \(\Theta(\varepsilon^{-1})\) samples for accuracy \(\varepsilon\) as \(\varepsilon\to0\). The tent construction uses the classical Lipschitz integration lower-bound mechanism. Here the lower and upper transfers to the nonlinear Jacobi exit map are obtained from the estimates below. [Novak, numerical integration complexity, §1](https://arxiv.org/abs/1409.6714)

## Midpoint reconstruction

For each of \(n\) equal cells use its midpoint sample as the constant coefficient \(Q\) on the cell. Integrating the pointwise Lipschitz error gives \(\|K-Q\|_1\le L/(4n)\). The estimate \(|V(K)-V(Q)|\le(1+M/2)g^{-2}\|K-Q\|_1\) holds for any bounded measurable \(K,Q\) with these uniform caps. To see this, let \((Jf)(u)=\int_0^u (u-s)f(s)\,ds\). The equation \(X_K=1+J(KX_K)\) gives \(\|X_K\|_\infty\le1/g\), because \(J\) on bounded inputs has norm \(1/2\). Subtracting the two equations and using \(\|Jf\|_\infty\le\|f\|_1\) gives \(g\,\|X_K-X_Q\|_\infty\le \|K-Q\|_1/g\). Integrating the acceleration yields
\[
 |V(K)-V(Q)|\le M\|X_K-X_Q\|_\infty+\|K-Q\|_1/g
 \le \frac{1+M/2}{g^2}\|K-Q\|_1.
\]
 The piecewise constant equation supplies a finite reconstruction via ordered \(2\times2\) matrix exponentials. For rational data the script instead bounds the exponential tail using its Taylor series.

## Identical adaptive transcripts

Run any deterministic rule on \(K=0\). Add \(0,1\) to its distinct interior sample points and sort them. Each gap of length \(h\) can hide the clipped tent \(\min(M,L\,\mathrm{dist}(u,\partial\mathrm{gap}))\), whose integral is \(\Phi(h)\). For a smooth profile, shrink each tent to a subinterval obtained by trimming \(2\epsilon\) at each end, omitting an empty subinterval, and convolve with a nonnegative smooth unit-mass kernel supported in \([-\epsilon,\epsilon]\). The result \(f_\epsilon\) is compactly supported away from the nodes. It is nonnegative, retains the uniform and Lipschitz caps, and its integral tends to the sum of the gap masses. One can convolve the sum of the trimmed tents with the same kernel because the piecewise sum, extended by zero, already has Lipschitz constant \(L\). The profiles \(f_\epsilon\) and \(-f_\epsilon\) produce the zero transcript, including the same sample locations and stopping decision, by induction over queries. Convexity of \(\Phi\) gives total mass at least \((n+1)\Phi(1/(n+1))\) in the limit. If there are fewer than \(n+1\) gaps, pad the list with zeros before applying convexity.

For nonnegative \(f\) under the cap, \(X_f\ge1\) by the Volterra series with nonnegative terms. For \(-f\), up to a possible first zero the solution satisfies \(X_{-f}\le1\) by its nonpositive acceleration. The integral equation there gives \(X_{-f}\ge1-M/2>0\), excluding a first zero and establishing the bound over the whole window. Thus \(V(f)-V(-f)\ge(2-M/2)\int f\). The common output incurs at least half this gap on one of the profiles. Taking the smooth limit proves the lower bound.

The replay uses asymmetric gaps covering both branches of \(\Phi\). For the exit calculation it uses \(f(u)=(u-1/4)^2(3/4-u)^2\) on \([1/4,3/4]\), extended by zero. The precursor has \(M=1/256,\ L=1/16\). Smoothing with any nonnegative unit-mass kernel supported in \([-1/10000,1/10000]\) changes the precursor by at most \(L/10000\) in \(L^1\) and preserves the caps. The script includes this uncertainty, the midpoint error, and the Taylor tail in its certified velocity intervals.
