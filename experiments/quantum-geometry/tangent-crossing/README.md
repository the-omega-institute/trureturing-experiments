# The temporal tangency threshold for cold transport

The three-amplitude cold transport model has polynomial high-frequency transfer on a compact slab when the detuning has a simple or quadratic zero. At higher order, nonzero real feedback gives stretched-exponential amplification over a shrinking interval, with an exponent that matches the uniform upper bound. [Simple crossing](https://github.com/the-omega-institute/trureturing-experiments/tree/bea15b10aa12455f15c2a72af36bcc5f22f7d3de/experiments/quantum-geometry/drift-crossing) · [Research issue #1883](https://github.com/the-omega-institute/trureturing-experiments/issues/1883)

## Polynomial loss through order two

Consider the ordinary differential equations for each positive spatial frequency \(k\):
\[
 s'=-ik\Delta(t)s+\beta(t)d,\qquad
 \nu'=ikF(t)s,\qquad d'=-D(t)\nu,
 \qquad \Delta(t)=t^m c(t).
\]
Here \(m\) is a positive integer, \(c,F\) are continuously differentiable on \([-T,T]\), and \(c\) is real with \(|c|\) uniformly bounded below. The coefficients \(\beta,D,F\) are real and continuous. All coefficient bounds are independent of \(k\).

Set \(W=\Delta\nu+Fs\). For \(t\ne0\), write \(h=|\Delta|\), \(q=\Delta'/\Delta\), \(x=s/\sqrt h\), and \(y=W/\sqrt h\). The exact outer equations are
\[
\begin{aligned}
 x'&=(-ik\Delta-q/2)x+\beta d/\sqrt h,\\
 y'&=(q/2)y+(F'-qF)x+F\beta d/\sqrt h,\\
 d'&=-D\,\operatorname{sgn}(\Delta)(y-Fx)/\sqrt h.
\end{aligned}
\]
The scalar phase gives zero contribution to norm growth. The remaining generator norm is bounded by \(C(1+|t|^{-1}+|t|^{-m/2})\). For \(|t|\ge\delta=k^{-2/(3m)}\) the transformation and inverse have norm at most \(C\delta^{-m/2}=Ck^{1/3}\). Integrating the bound gives only a logarithm in \(k\) for \(m\le2\). For \(m>2\) the additional term is bounded by \(Ck^{(m-2)/(3m)}\).

For \(|t|\le\delta\), use \(s,k^{-2/3}\nu,k^{-1/3}d\). The non-skew coefficients are bounded by \(Ck^{1/3}\) in these variables. The integrated bound is at most \(Ck^{(m-2)/(3m)}\). The inverse costs at most \(k^{2/3}\). Combining up to two outer segments and the central segment gives a polynomial transfer bound for \(m\le2\). For \(m>2\) it gives
\[
 \sup_{t,u\in[-T,T]}\|S(t,u;k)\|\le C k^P
     \exp\!\bigl(C k^{(m-2)/(3m)}\bigr)
\]
for sufficiently large \(k\). The estimates apply in either time direction. A bounded range of frequencies is handled by the finite-time ordinary differential equation estimate.

## Sharp growth scale at higher tangency

Assume \(m>2\) and \(\beta(0)F(0)D(0)\ne0\). In the central coordinates the generator is \(k^{1/3}(B(t)-i k^{2/3}\Delta(t)E_{11})\), where the cyclic entries of \(B\) are \(\beta,iF,-D\). The three simple eigenvalues of \(B(0)\) solve \(\mu^3=-i\beta(0)F(0)D(0)\). One has positive real part \(\gamma=(\sqrt3/2)|\beta(0)F(0)D(0)|^{1/3}\). The other two real parts are \(0,-\gamma\).

Restrict to \(|t|\le h_0\delta\) for a sufficiently small fixed \(h_0>0\). In the fixed eigenbasis of \(B(0)\), the generator divided by \(k^{1/3}\) differs from that diagonal matrix by a perturbation of norm at most \(r<\gamma/(4\sqrt2)\) for large \(k\). The detuning perturbation has size at most a constant times \(h_0^m\), and continuity controls the other entries on the shrinking window. Write \(u\) for the unstable scalar coordinate and \(v\) for the other two. In the cone \(\|v\|\le |u|\), the lower derivative of \(|u|\) is at least \(k^{1/3}(\gamma-r\sqrt2)|u|\), while the upper derivative of \(\|v\|\) is at most \(k^{1/3}r\sqrt2|u|\). The strict inward inequality on the boundary preserves the cone. Starting on the unstable eigenline therefore gives growth of at least \(\exp(c_0 k^{(m-2)/(3m)})\) in the balanced coordinates. The fixed eigenbasis change has a constant norm and returning to the original coordinates loses at most a factor proportional to \(k^{2/3}\). This proves the matching exponent for the supremum over time pairs. The witnessing times tend to the crossing with \(k\).

The lower bound uses nonzero feedback at the crossing. The upper bounds require only the stated coefficient regularity. In the complete fluid–gravity model, establishing the order of a ray tangency and controlling the remaining microlocal modes and physical constraints are separate problems.

## Replay

The standard-library script compares central-window norms under a doubled integration resolution. It uses \(c=F=D=1\), \(\beta=-1\), and initial data on the positive real-part eigenline. It also checks the exact relations between the frequency, the window length and the normalized detuning.

~~~sh
python3 -B ch39-tangent-crossing.py
~~~
