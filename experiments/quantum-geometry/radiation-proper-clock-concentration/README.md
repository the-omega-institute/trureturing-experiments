# Curvature concentration at the fixed proper deadline

Use the fixed proper-time source and the two equal-energy Gaussian radiation states of the pointwise prefactor experiment. Write \(\tau_*=\tau_0(T)\), \(D_\lambda(\tau)=R_{2,\lambda}(\tau)-R_{1,\lambda}(\tau)\), and \(D_\lambda^*=D_\lambda(\tau_*)>0\) for small \(\lambda>0\). Let \(B=a_0(T)>0\), let \(\beta>0\) be the common first conformal displacement coefficient of the fixed deadline, and set
\[
 k_*=\frac{(2\sqrt a+\sqrt g)^2}{B\beta^2}.
\]
The parameters \(a,g>0\) specify the flat source and pairing edge. Then the normalized curvature profile at proper distance \(\lambda^2 u\) from the deadline converges to \(e^{-k_*u}\), locally uniformly and in every finite \(L^p(0,\infty)\) for \(p\ge 1\). In \(L^p\) extend the profile by zero outside the observed interval. [Pointwise prefactor and short-prefix estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/203b7d206b9571f09192b5e1b9043fc930fefdeb/experiments/quantum-geometry/radiation-proper-clock-prefactor/README.md)

## Convergence and a bound on the full observation interval

The two metrics agree in conformal time through \(T\). Their proper clocks therefore cross \(T\) at the same proper time \(\tau_c(\lambda)\), and their curvature difference is zero before this crossing. For \(\tau_c<\tau\le\tau_*\) put
\[
 d(\tau)=\max_j\big(\eta_j(\tau)-T\big),\qquad d_*=d(\tau_*),\qquad
 h(d)=\frac{d^7e^{-L^2/d}}{\log(1/d)},\qquad L=2\sqrt a+\sqrt g.
\]
Here \(\eta_j\) is the inverse proper clock of state \(j\). The signed potential estimate of the prefactor experiment holds uniformly at every \(0<d\le d_*\). The sup norm of the potential difference on the prefix through \(T+d\) is bounded by \(C\lambda^2 h(d)\). Since the two metrics have the same data at \(T\), two integrations in the scale-factor equation give a bound \(C d^2\lambda^2 h(d)\) on their scale difference. Integrating once more and inverting the clock gives a bound \(C d^3\lambda^2 h(d)\) on \(|\eta_2-\eta_1|\). Both conformal times exceed \(T\) after the crossing. The two positive conformal displacements differ by \(o(d^2)\) uniformly in this interval, since \(d_*=O(\lambda)\). Because \((\log h)'=O(d^{-2})\), replacing \(\eta_1-T\) by \(d\) in \(h\) has a uniformly vanishing relative error. Evaluation of \(R=6Q/a^2\) on the two clocks therefore gives
\[
 D_\lambda(\tau)=C_0\lambda^2 h(d(\tau))(1+o(1)),
\]
uniformly for \(\tau_c<\tau\le\tau_*\), with the positive conformal prefactor \(C_0=6cK/(\mathfrak h B^2)\) of the input experiment. The scale and clock errors are uniform by the same short-prefix integral bounds and bounded first derivatives of \(R\). This proves positivity after the crossing.

For bounded \(u\ge0\), the inverse clock slopes tend uniformly to \(1/B\) near the endpoint. Thus \(d(\tau_*-\lambda^2u)=d_*-\lambda^2u/B+o(\lambda^2)\), with uniform error on bounded \(u\)-intervals. Since \(d_*/\lambda\to\beta>0\), the exponential factor gives the asserted \(e^{-k_*u}\) limit. The polynomial and logarithmic ratios tend uniformly to one there.

Both inverse clock slopes have a positive lower bound \(m_0\) throughout the observation interval. Taking their maximum preserves the bound \(d_*-d(\tau_*-\lambda^2 u)\ge m_0\lambda^2u\). For \(0<d\le d_*\), the prefactor \(d^7/\log(1/d)\) is increasing for sufficiently small \(d_*\). Hence
\[
 \frac{h(d)}{h(d_*)}\le
 \exp\!\left[-L^2(d_*-d)/d_*^2\right].
\]
Together with \(d_*=O(\lambda)\) and exact zero before the crossing, this bounds the full normalized curvature profile by \(C e^{-k_0 u}\) with \(k_0>0\) independent of \(\lambda\). Dominated convergence proves the \(L^p\) result.

## Observable integrated responses

Changing variables to \(u=(\tau_*-\tau)/\lambda^2\) gives
\[
 \|D_\lambda\|_{L^p([\tau_i,\tau_*])}\sim
 D_\lambda^*\left(\frac{\lambda^2}{p k_*}\right)^{1/p},\qquad
 \|D_\lambda\|_\infty\sim D_\lambda^* .
\]
The last conclusion also follows directly from the uniformly relative profile and monotonicity of \(d\) and \(h\). If a bounded weight satisfies \(w(\tau_*-x)=w_jx^j+o(x^j)\) for \(x\downarrow0\), with integer \(j\ge0\) and \(w_j\ne0\), then
\[
 \int_{\tau_i}^{\tau_*}w(\tau)D_\lambda(\tau)\,d\tau
 \sim \frac{w_j\,j!}{k_*^{j+1}}\lambda^{2(j+1)}D_\lambda^*.
\]
For this change of variables the polynomially weighted bound is integrable. Where \(x\) stays bounded away from zero, the exponential bound also beats the extra fixed powers of \(\lambda^{-1}\). The formula includes a continuous weight nonzero at the deadline when \(j=0\).

The proper Hubble rates obey the same incoming value and \(\dot H=R/6-2H^2\). This gives exactly
\[
 \Delta H(\tau_*)=\frac16\int_{\tau_i}^{\tau_*}
 e^{-2\int_s^{\tau_*}(H_1+H_2)(r)\,dr}D_\lambda(s)\,ds.
\]
The weight is uniformly bounded and converges to one on the rescaled interval. Integrating \(\Delta H\) once more gives \(\Delta\log a\), with the weight of this curvature integral now equal to \((\tau_*-s)(1+O(\tau_*-s))\) near the deadline by uniform Hubble bounds. Therefore
\[
 \Delta H(\tau_*)\sim \frac{\lambda^2 D_\lambda^*}{6 k_*},\qquad
 \Delta\log a(\tau_*)\sim \frac{\lambda^4 D_\lambda^*}{6 k_*^2}.
\]
These compare the two observables at the same proper time and with the same incoming scale. [Curvature and comoving-clock equations](https://github.com/the-omega-institute/trureturing-experiments/blob/b66d6add2a6b8c89925b86cc7559d71962cf6ca3/experiments/quantum-geometry/radiation-proper-clock-reconstruction/README.md)

## Replay

Run the companion with Python 3. It checks the rescaled profile, its exponential domination in a model clock, and the finite-\(p\) and weighted integrated readouts. When passing immutable source files, give the prefactor and proper-clock READMEs in that order.
