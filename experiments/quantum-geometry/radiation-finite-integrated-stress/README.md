# Finite-amplitude matching at finitely many integrated stress snapshots

Use the spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\) and the exact mixed Gaussian state of the real massless minimally coupled scalar. Here \(t\) is conformal time. Keep the incoming state and stress prescription fixed and change the positive conformal factor to \(At(1+u)\). Take \(u\) real, smooth and compactly supported in any fixed nonempty cylinder \((a,b)\times U\) with \(\eta_0<a<b\). Fix distinct \(T_i\ge b+\eta_0\) for \(1\le i\le n\) and a nonnegative integer \(m\).

There are arbitrarily small nonzero pulses \(u\) for which, at every selected time, the first \(m+1\) time jets (orders zero through \(m\)) of both spatially integrated stress differences vanish. The differences are the comoving energy and the stress trace on the common late geometry. The same pulses also preserve the integrated late energy limit and the rescaled integrated trace limit. [Both integrated limits on the exact state](https://github.com/the-omega-institute/trureturing-experiments/blob/6566c6376d72cfa62ec9b41012d6deeac38ca680/experiments/quantum-geometry/radiation-joint-asymptotic-kernel/README.md)

## A set of sufficient observations

Let \(Z(t)=\int_{\mathbb R^3}\Delta\langle\chi^2(t,x)\rangle\,dx\) for the conformally scaled field \(\chi=At\,\phi\) in the late region. Put \(E=\int(At)^4\Delta\rho\,dx\) and \(K=t^2\int (At)^4\Delta\Theta\,dx\). The exact integrated formulas are
\[
 E(t)=E_\infty-\frac{Z'(t)}{2t}+\frac{Z(t)}{2t^2},
 \qquad K(t)=\frac{t^2 Z''(t)-2t Z'(t)+2Z(t)}{2}.
\]
They hold on the common late geometry by the minimal stress identity and the spatial integral of its Laplacian. The preceding large-time estimates give \(K(t)\to Z_\infty=\lim Z(t)\). Therefore it suffices to set the following \(d=2+n(m+3)\) observations to zero:
\[
 \mathcal O(u)=\big(E_\infty,Z_\infty,\{Z^{(j)}(T_i):1\le i\le n,\ 0\le j\le m+2\}\big).
\]
Multiplication by the common smooth positive time factors preserves vanishing through order \(m\).

On a finite-dimensional smooth family with common compact pulse support, every component of \(\mathcal O\) is smooth near zero. For the limits this is the constant-amplitude representation of the outgoing Wick difference and the energy work identity. For the finitely many Wick observations, the same covariance representation uses all the oscillatory amplitudes as well. Parameter differentiation of the Cauchy equations and the normalized vacuum scattering amplitudes gives the same derivative bounds at each fixed parameter order. The infrared bounds persist under parameter differentiation because the zero-frequency incoming velocity mode still returns exactly to \(t\). Arbitrary fixed Wick time derivatives only insert powers of the radial frequencies. They preserve infrared integrability and are controlled in the ultraviolet by the rapid outgoing pairing decay for the vacuum and pure disturbance terms, and by the moments of the incoming spectrum for the interference term. These estimates hold on a bounded time strip containing the finitely many observations and justify differentiation under the integrals.

## Independence from separated Cauchy poles

Choose a fixed real compact spatial bump \(h\) in \(U\) of integral one. In a direction \(v(s,x)=w(s)h(x)\), the spatial integral of the varied potential is \(\mathcal D w=w''+2w'/s\). The spatial zero mode of the first-order Wick response on exact radiation is
\[
 D Z(T)[v]=\int_a^b \left[\frac{c_*}{T-s}+2\left(L-\frac{\gamma}{s}+\frac{\gamma}{T}\right)\right]\mathcal D w(s)\,ds ,
 \qquad c_*>0,
\]
where \(L\) is the stationary lag constant of the incoming state. All these scalar kernels are smooth on the compact source support. For the \(j\)-th observation derivative in \(T\), the Cauchy term has coefficient \((-1)^j j!c_*\) and order \(j+1\). Transfer \(\mathcal D\) to the kernel by integration by parts, giving its transpose \(\mathcal D^\top f=f''-(2f/s)'\) in the source variable. This yields at \(s=T_i\) a pole of order \(j+3\) with coefficient \((-1)^j(j+2)!c_*\) in powers of \((T_i-s)^{-1}\). The other terms have smaller pole order there, and the kernels of the other observation times are analytic at \(T_i\). [Exact radiation Wick kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/4d91467efe6d4688bd782aace1e0a4f703bd8cbf/experiments/quantum-geometry/radiation-exact-spatial-return/README.md#the-exact-delayed-kernel)

The two asymptotic observation derivatives are represented against \(w\) by \(D/s^2+20\gamma/s^5\) and \(4L/s^2-12\gamma/s^3\), respectively, with \(\gamma>0\). They have no poles at any \(T_i\). If a linear combination of all \(d\) observations annihilates every \(w\in C_c^\infty((a,b))\), the combined rational weight vanishes on \((a,b)\) and hence identically. At each \(T_i\), compare the highest remaining pole and then descend in order. Every coefficient of a Wick observation vanishes. For the remaining relation, multiplication by \(s^5\) and comparison of the constant and quadratic coefficients give zero coefficients for the two asymptotic weights. Thus \(D\mathcal O(0)\) maps this space of directions onto \(\mathbb R^d\). The same argument works with \(w\) supported in any nonempty open subinterval of \((a,b)\).

Choose \(d\) real compact directions whose images form a basis and choose one more direction with disjoint time support. Apply the finite-dimensional implicit function theorem to \(\mathcal O=0\), using the latter coordinate as the free parameter. The rank condition is exactly the independent-observation calculation above. The resulting curve has nonzero metric pulses at all sufficiently small nonzero parameter values, since the freely varying direction has support disjoint from the transverse directions. Its nearby metrics remain positive. The construction matches integrated scalar observations. Pointwise stress and the full semiclassical equations impose additional conditions.

## Replay

The companion checks the pole leading coefficients and evaluates the translated rational weights against a finite fixture using exact arithmetic. In the fixture three Wick derivatives and the two limit observations have full rank even at a single selected time. The all-times and all-orders independence follows from the pole argument.

Supply the pinned joint-limit and linear exact-state trace READMEs in that order.

```sh
python3 ch39-radiation-finite-integrated-stress.py joint.md linear.md
```
