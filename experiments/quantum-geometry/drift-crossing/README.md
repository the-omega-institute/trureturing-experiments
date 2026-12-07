# A simple time crossing of the cold scalar–dust resonance

The cold three-amplitude scalar–dust model can have a frozen growth rate of order \(k^{1/3}\) at a time when the scalar and material transport speeds coincide. When their relative speed vanishes transversally in time, the exact transfer matrix of this time-dependent model grows at most polynomially in the wave number on the fixed time interval. [Cold frozen feedback calculation](https://github.com/the-omega-institute/trureturing-experiments/tree/0107921638d07a97b46d7f784076994cead49016/experiments/quantum-geometry/dust-spectral) · [Research issue #1867](https://github.com/the-omega-institute/trureturing-experiments/issues/1867)

## The crossing system

Fix a finite time interval \([-T,T]\). Consider the spatial Fourier components of a system with time-dependent coefficients, after removing the common dust transport phase. Write \(s\) for the signed scalar wave amplitude, \(\nu\) for the longitudinal material velocity derivative amplitude, and \(d\) for the density variation. At positive wave number \(k\) use
\[
 \dot s=-ik\Delta(t)s+\beta(t)d,\qquad
 \dot\nu=ikF(t)s,\qquad
 \dot d=-D(t)\nu .
\]
Here the relative speed \(\Delta\) is real, \(\Delta(0)=0\), and \(|\Delta(t)|\ge c|t|\) on the interval for some \(c>0\). Assume \(\Delta,F\) are continuously differentiable and \(\beta,D\) are continuous, with bounds independent of \(k\). The frozen system at \(t=0\) has \(\lambda^3=-i k\beta(0)F(0)D(0)\). For real nonzero \(\beta(0)F(0)D(0)\), one root has positive real part \(\sqrt3\,|k\beta(0)F(0)D(0)|^{1/3}/2\).

## Polynomial bound for the exact transfer

Off the crossing, use the variable
\[
 W=\Delta\,\nu+F s .
\]
Differentiating it cancels the two terms \(ik\Delta F s\). The transformed system is
\[
 \begin{split}
 \dot s&=-ik\Delta s+\beta d,\\
 \dot W&=\frac{\dot\Delta}{\Delta}W+
       \left(\dot F-F\frac{\dot\Delta}{\Delta}\right)s+F\beta d,\\
 \dot d&=-\frac{D}{\Delta}(W-Fs).
 \end{split}
\]
The large diagonal term in \(s\) is skew Hermitian. In the Euclidean norm of \((s,W,d)\), the other terms are bounded by \(C_0+C_1/|t|\), with constants independent of \(k\). On either outer interval \(\delta\le |t|\le T\), differentiating the squared norm and applying Grönwall gives a transfer bound of the form \(C(T/\delta)^{C_1}\), valid in either time direction. The change of variables has bounded forward norm and inverse norm \(O(\delta^{-1})\) there.

For sufficiently large \(k\), take \(\delta=k^{-1/3}<T\). On the central interval \(|t|\le\delta\), use \((s,k^{-2/3}\nu,k^{-1/3}d)\). Its three non-skew entries have size \(O(k^{1/3})\). The time length is at most \(2k^{-1/3}\), so the transfer and its inverse in these variables are bounded by a constant independent of \(k\). Returning to the original coordinates costs at most \(k^{2/3}\). For bounded \(k\), a fixed-interval ODE estimate absorbs the missing large-wave-number condition into the constant.

Combining the two outer transfers and the central transfer yields constants \(C,P\) such that the original transfer between any two times in \([-T,T]\) has norm at most \(C(1+k)^P\). Each estimate holds for subsegments of the stated intervals, so the same constants handle times starting or ending inside any of them. Reality-compatible negative modes have the conjugate evolution. Thus this spatial Fourier model gives a fixed finite Sobolev loss on the time interval. The simple speed crossing permits a large instantaneous frozen rate together with polynomial transfer. For the full Einstein–æther–dust system, determining the actual speed detuning and controlling variable spatial coefficients and the subsidiary constraints remain open.

## Uniformity on the cold pressure scale

Keep the same detuning and add the frozen longitudinal pressure term to the time-dependent model,
\[
 \dot\nu=ikF(t)s+\frac{\sigma(t)^2 k^{2/3}}{D(t)}\,d .
\]
Assume in this extension that \(D\) is continuously differentiable, bounded away from zero, and has bounded derivative. The real function \(\sigma\) is continuously differentiable and uniformly bounded. The estimates below allow \(\sigma=0\), a fixed positive \(\sigma\), and time-dependent profiles for which \(|\dot\sigma|\le C|\sigma|\). As an alternative to the relative derivative bound, assume a uniform bound on the number of monotonicity intervals of \(\sigma^2\). Either condition bounds the variation of the logarithm of the positive acoustic weight defined below.

Set \(M=(1+\sigma^2 k^{2/3})^{1/2}\). Off the crossing, retain \(W=\Delta\nu+F s\) and put \(Z_1=DW/M,\ Z_2=\Delta d\). Direct differentiation gives
\[
\begin{split}
 \dot s&=-ik\Delta s+\frac{\beta}{\Delta}Z_2,\\
 \dot Z_1&=\left(\frac{\dot D}{D}+\frac{\dot\Delta}{\Delta}
                 -\frac{\dot M}{M}\right) Z_1
       +\frac{D}{M}\left(\dot F-F\frac{\dot\Delta}{\Delta}\right)s
       +\left(\frac{DF\beta}{M\Delta}+M-\frac1M\right)Z_2,\\
 \dot Z_2&=\frac{\dot\Delta}{\Delta}Z_2-MZ_1+DFs .
\end{split}
\]
Besides the diagonal phase \(-ik\Delta\), the large terms form the real skew pair \(+MZ_2,-MZ_1\). Both disappear from the Euclidean energy derivative. The remainder is bounded by \(C(1+|t|^{-1})+|\dot M/M|\), uniformly in the scaled pressure. The relative derivative hypothesis gives \(|\dot M/M|\le C\). With uniform monotone pieces, each contributes at most \(\log(\sup M)\) to \(\int|\dot M/M|\), which is \(O(1+\log k)\). Both hypotheses therefore yield a polynomial outer transfer bound. The inverse transformation uses \(d=Z_2/\Delta\) and \(\nu=(M Z_1/D-Fs)/\Delta\), whose norms cost at most \(O(k^{1/3}\delta^{-1})\) for \(|t|\ge\delta\).

On the middle interval \(\delta=k^{-1/3}\), the previous scaling bounds the additional pressure entry by \(C k^{1/3}\) as well. Its time-integrated norm is uniformly bounded. Thus the full transfer is bounded by \(C(1+k)^P\) uniformly throughout any bounded allowed set of scaled pressures, including the critical discriminant. When the coefficients are held fixed at the crossing, the rescaled dispersion is \(z^3+\sigma^2 z+i\beta FD=0\). The transfer estimate uses the time-varying detuning and applies on both sides of that frozen threshold. The extension still concerns the time-dependent three-amplitude system. [Pressure cutoff](https://github.com/the-omega-institute/trureturing-experiments/tree/a124c10149dc351a78dab8fe208b60d9dc7ca750/experiments/quantum-geometry/cold-pressure)

## Uniform transfer without tying pressure to wave number

Use the same compact time slab, real simple detuning \(|\Delta(t)|\ge c|t|\), and bounded \(\Delta',F',D'\) with \(D\) bounded away from zero. Let \(q(t)\) be real, bounded and continuously differentiable. Assume either \(|q'|\le C|q|\) or finitely many monotonic pieces of \(q^2\). For \(0\le\epsilon\le\epsilon_0\) and a positive integer \(k\), consider
\[
 \dot s=-ik\Delta s+\beta d,\qquad
 \dot\nu=ikF s +\epsilon^2 q^2 k^2 d/D,\qquad
 \dot d=-D\nu .
\]
The other coefficients are fixed. Negative wave numbers are obtained by conjugacy.

For \(|t|\ge\delta=k^{-1/3}\) use \(M=(1+\epsilon^2 q^2 k^2)^{1/2}\), \(W=\Delta\nu+F s\), \(Z_1=DW/M\), and \(Z_2=\Delta d\). These are the same outer variables as on the cold pressure scale, with the full pressure weight. Their large terms are the scalar skew phase and the acoustic pair \(+M Z_2,-M Z_1\). The remainder is bounded by \(C(1+|t|^{-1})+|\dot M/M|\). Under the relative derivative hypothesis the last term is uniformly bounded. Under the monotonicity hypothesis its integral is \(O(1+\log k)\), since \(1\le M\le C(1+k)\). The inverse variables use \(d=Z_2/\Delta\) and \(\nu=(M Z_1/D-Fs)/\Delta\), whose worst original-norm cost is \(O(k^{4/3})\) on these intervals. Both outside transfers therefore have a uniform polynomial bound.

On the central interval use \(\kappa=k^{1/3}\), \(\Lambda=(\kappa^2+\epsilon^2 q^2 k^2)^{1/2}\) and the variables \(Y_1=D\nu/\kappa^2\), \(Y_2=\Lambda d/\kappa^2\). Directly,
\[
 \begin{split}
 \dot s&=-ik\Delta s+\beta\frac{\kappa^2}{\Lambda}Y_2,\\
 \dot Y_1&=\frac{\dot D}{D}Y_1+i\kappa DF s+
                    \left(\Lambda-\frac{\kappa^2}{\Lambda}\right)Y_2,\\
 \dot Y_2&=\frac{\dot\Lambda}{\Lambda}Y_2-\Lambda Y_1 .
 \end{split}
\]
The acoustic pair with frequency \(\Lambda\) contributes zero to the energy derivative. The remaining terms have size \(O(\kappa)+|\dot\Lambda/\Lambda|\), using \(\Lambda\ge\kappa\). The length of the central interval is \(2/\kappa\). The logarithmic derivative is either uniformly bounded or has integral \(O(1+\log k)\) by the same monotonicity argument. The transformation and inverse have polynomial bounds, since \(\kappa\le\Lambda\le C(1+k)\). Thus for all pairs of times \(t,u\), the exact unscaled transfer \(S_\epsilon(t,u;k)\) satisfies
\[
 \|S_\epsilon(t,u;k)\|\le C(1+k)^P
\]
with constants independent of \(\epsilon\). Bounded and zero wave numbers follow from the ordinary finite-time ODE estimate.

## A rate for the normal-form cold limit

The pressure-supported and cold mode generators differ only by the velocity–density entry of size at most \(C\epsilon^2 k^2\). The Duhamel identity for the difference of transfers, with the uniform estimates on both sides of the perturbation, gives
\[
 \|S_\epsilon(t,u;k)-S_0(t,u;k)\|
     \le C\epsilon^2(1+k)^{2P+2}.
\]
The same difference has bound \(2C(1+k)^P\). Interpolating these two positive bounds yields, for \(0\le\theta\le1\),
\[
 \|[S_\epsilon(t,u)-S_0(t,u)]\,v\|_{H^r}
     \le C_\theta\,\epsilon^{2\theta}
          \|v\|_{H^{\,r+P+\theta(P+2)}} .
\]
Thus the time-only model has a quantitative cold limit with finite derivative loss for each positive rate exponent in this range. At the baseline loss \(P\), each fixed \(H^{r+P}\) datum also converges strongly, uniformly in the two times. Indeed each fixed mode converges uniformly by the mode estimate and the uniform baseline bound controls the Fourier tail. The estimate compares exact dynamics of the three amplitudes. Controlling spatial coefficients and all subsidiary rows in the constrained fluid–gravity system remains open.

## Replay

The rational checks verify the exact cancellation and norm-scale exponents in a constant-coupling fixture. The transfer calculation integrates all three basis columns for \(\Delta(t)=t\), \(\beta=-1\), \(F=D=1\). A doubled resolution checks the numerical Frobenius norm of the transfer on a fixed interval. The pressure replay also checks the exact outer transformation and compares transfer norms at critical and higher scaled pressure. The full-pressure replay checks a central skew fixture and the quadratic transfer convergence at three fixed modes. The analytic estimates supply uniform control over wave number.

~~~sh
python3 -B ch39-drift-crossing.py
~~~
