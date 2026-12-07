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

## Replay

The rational checks verify the exact cancellation and norm-scale exponents in a constant-coupling fixture. The transfer calculation integrates all three basis columns for \(\Delta(t)=t\), \(\beta=-1\), \(F=D=1\). A doubled resolution checks the numerical Frobenius norm of the transfer on a fixed interval. The analytic estimates give the uniform bound.

~~~sh
python3 -B ch39-drift-crossing.py
~~~
