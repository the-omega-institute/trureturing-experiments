# Weak limits of asymptotically optimal radiation windows

Keep the exact massless radiation torus and vacuum reference of the joint window experiment. Let \(h\) be the rescaled reciprocal-lattice spacing. Fix \(z_0>R>0\), and take smooth nonnegative left and right windows with distance from \(z_0\) in \([d/2,R]\), where \(d=d(h)\to0\). Define \(L=\log(2R/d)\), assume \(hL^2\to0\), and let \(A=\lim_{h\downarrow0}3\log(1/h)/(2L)\) exist in \([0,\infty]\). Assume their normalized finite-scale imaginary covariance has the sharp deficit coefficient \(\pi^4/2\) after multiplication by \(L^2\). Standardize their centered observables using their exact vacuum variances.

Set
\[
 \gamma=\min\{1,A\},\qquad
 \rho=\gamma-\frac{\sin(2\pi\gamma)}{2\pi}.
\]
Every such family has an ordered Gaussian limit in each fixed normal state of the reference representation. The diagonal ordered covariances in the Gaussian formula are \(\rho\) and the left-to-right cross covariance is \(-i\rho\). In particular, the variance of each vacuum law is one at every \(h\). Along \(d=h^\beta\) the weak limit retains full variance for \(\beta\le3/2\) and a fraction \(\rho<1\) for \(\beta>3/2\). For example \(\beta=3\) retains half. Along \(d=2R\exp(-h^{-1/4})\) the limiting law is a point mass. This holds for all asymptotically optimal positive windows, with no uniform derivative assumption on them.

## Profile and sign

Use the \(b=q'+q/z\) profiles, with \(q(z)=g(\sigma)/(4\sigma^2)\) in \(z=4\sqrt{\sigma}\). Normalize each profile to unit \(L^2\) norm by positive rescaling of the window. Put \(s=\log(2x/d)/L\) in the left and right distance coordinate \(x\). In this coordinate the unitary map sends the distance profile \(b\) to \(\sqrt{Lx}\,b\). The uniform \(O(h)\) lattice covariance transfer and \(hL^2\to0\) imply that the continuum pair is also asymptotically optimal. The sharp-profile result gives \(L^2(0,1)\) convergence to the first Dirichlet profile, up to signs.

The signs are determined by positivity of \(q\). Choose a smooth nonnegative nonincreasing \(\psi(s)\) equal to one near zero and zero beyond a fixed \(s_0<1\). The distance test \(w=x^{-1/2}\psi(s)/\sqrt L\) is nonnegative, satisfies \(w'\le-w/(2x)\) and has support where \(x\to0\). On the left,
\(\int b w\,dx=\int q(w'+w/(z_0-x))\,dx\le0\) for small \(h\).
On the right \(\int b w\,dx=\int q(-w'+w/(z_0+x))\,dx\ge0\).
There are no boundary terms since the windows vanish at the endpoints. The sine has positive pairing with \(\psi\). Hence the actual oriented log profiles converge to \(-u,+u\), respectively, where \(u(s)=\sqrt2\sin(\pi s)\).

The same convergence provides a lower bound for the masses. For any fixed \(0<\eta<1\), choose a nonnegative nonzero smooth bump \(\psi_\eta\) supported in \((1-\eta,1-\eta/2)\), and now test against \(w_\eta=x^{-1/2}\psi_\eta(s)/\sqrt L\). For each unit \(b\), \(|\int b w_\eta|\ge c_\eta>0\) for all sufficiently small \(h\). On this support \(x\ge R e^{-\eta L}\), and \(\|w_\eta'\|_\infty+\|w_\eta/z\|_\infty\le C_\eta L^{-1/2}e^{3\eta L/2}\). The same integration by parts gives
\[
 \int q(x)\,dx\ \ge\ c_\eta\sqrt L\,e^{-3\eta L/2}.
 \tag{1}
\]
The fixed window interval also gives \(\int |q|\,dx\le C\) for unit \(b\), by \((zq)'=zb\).

## Which part of the profile is below a frequency cutoff

Define the model distance profile \(v_h(x)=u(s)/\sqrt{Lx}\) for \(0<s<1\), extended by zero. Its norm is one. For \(P_*=e^{a_h L}\) with \(a_h\to a\in(0,\infty]\), the projection to \(|P|\le P_*\) of the Fourier transform of the reflected or translated model profile has the same \(L^2\) limit, in the sense of norm difference tending to zero, as the full Fourier transform of its restriction to \(s>1-\min(a,1)\).

For the proof, set a margin \(\delta>0\) in the log coordinate. The part with \(s<1-a-\delta\) is supported in \(x\le R e^{-(a+\delta)L}\). Cauchy–Schwarz bounds its \(L^1\) norm by the square root of that support length. Its Fourier mass below \(P_*\) is thus \(O(e^{-\delta L+o(L)})\). On the part with \(s>1-a+\delta\) use a smooth transition of fixed log width less than \(\delta/2\) to extend the profile away from the cut. Its derivative norm is at most \(C_\delta e^{(a-\delta/2)L}\), since differentiating produces a factor \(1/x\) and a bounded log derivative. At the outer boundary the sine has zero trace, so its zero extension has a square-integrable weak derivative. Plancherel makes the Fourier mass above \(P_*\) exponentially small for this part. The omitted transition bands have squared norm \(O(\delta)\). Let \(\delta\) decrease to zero. This proof also covers \(a=1\), \(a>1\) and \(a=\infty\), with the corresponding empty cut regions. For \(a=\infty\), the zero-extended sine model has derivative norm \(O(e^L)\), so the tail estimate applies directly. Sign changes, reflections and translations preserve the estimates.

Apply the result using the oriented approximations to \(b\). Their error remains \(o(1)\) under Fourier projection. The sharp radial cutoff lattice estimate transfers every pair of truncated Fourier covariances, including the complex cross term, up to \(O(h)\). On the continuum side, the corresponding restricted left and right profiles are disjoint, giving zero real cross covariance. Their imaginary cross term is the compressed normalized Carleman pairing with signs \(-,+\). The unit interval compression has Fourier multiplier \(\operatorname{sech}(\pi\xi/L)\) on the zero extensions and converges strongly to the identity by dominated convergence. This applies to the sine times the indicated interval characteristic function, which is held fixed in the log variable. After standardization, the limiting diagonal terms and minus the imaginary cross term are all
\[
 r(a)=\int_{\max(0,1-a)}^1 2\sin^2(\pi s)\,ds .
 \tag{2}
\]
For \(a\ge1\) this integral equals one. For \(0<a\le1\) it equals \(a-\sin(2\pi a)/(2\pi)\).

## Ordered products and the loss of the upper frequency part

For \(0<A<\infty\), choose an arbitrarily small fixed \(0<\delta<A\) and use the two cutoffs \(P_\pm=h^{-3/2}e^{\pm\delta L}\). The lower cutoff has \(a_h\to A-\delta\), and the upper one has \(a_h\to A+\delta\). Since the profile is normalized, the mass upper bound gives \(D(P)\le C(P+P^{-1})\) for each window. Below \(P_-\), the supremum of \(\lambda D\), where \(\lambda=(h/(2\pi))^{3/2}\), is \(O(h^{1/2}+e^{-\delta L})\). The ordered oscillator expansion controlled by the pair covariances now gives a Gaussian characteristic product with the covariances in (2) at \(a=A-\delta\). The homogeneous mode is negligible as before.

The middle band has limiting diagonal variance \(r(A+\delta)-r(A-\delta)\) for each standardized observable. A vacuum bound for unitary differences by the square root of the relevant variance controls each factor in the finite ordered product on that band. The discrepancy goes to zero when \(\delta\) decreases to zero.

Above \(P_+\), the mass lower bound (1) and the exact number coefficient \(D(P)\) give
\[
 \inf_{P\ge P_+}\lambda D(P)\ge c_\eta\sqrt L\,e^{(\delta-3\eta/2)L}\ \longrightarrow\ \infty
\]
by choosing \(0<\eta<\min(1,2\delta/3)\). The factor from exact vacuum standardization is bounded above and below by positive constants by covariance transfer. The spectral bottom of the sum of the centered upper-band quadratics is bounded below by minus the sum of their squared pair coefficients divided by the displayed minimum number coefficient. The numerator is bounded by the full vacuum variance. Apply this estimate first to finite sums. Each has zero vacuum mean, so shifting its bottom to zero gives a nonnegative random variable whose expectation is bounded by the same vanishing number. Markov's inequality gives convergence in probability to zero, uniformly in the finite cutoff. For each fixed \(h\), the centered infinite sum is the spectral limit of these commuting mode sums with finite vacuum variance. Passing to this limit preserves the probability bound, or equivalently the bound on the mean absolute value. Indeed a centered variable with lower bound \(-S_h\) has \(\mathbb E|Z|\le2S_h\). The inequality \(|e^{itx}-1|^2\le2|t||x|\) then gives a vacuum squared norm at most \(4|t|S_h\) for the exponential minus the identity. Telescoping does the same for each finite ordered product.

Combine the three bands using their separate mode factors and then send \(\delta\downarrow0\). The surviving ordered Gaussian covariance is (2) at \(a=A\), namely \(\rho\). For \(A=0\), use only \(P_+\): the upper band has the same spectral bound and the standard deviation below \(P_+\) tends to \(\sqrt{r(\delta)}\), which vanishes as \(\delta\downarrow0\). For \(A=\infty\), use only \(P_-\): the expansion below it has the same small parameter and the variance above it vanishes by (2). The same limit in every fixed normal state follows by trace-norm approximation by a fixed bounded-occupation head and vacuum tail. The compact time interval and normalized profile give vanishing head coefficients of order \(h^{1/2}\), including the homogeneous mode on a fixed Schwartz subspace. The trace-norm approximation applies to the ordered unitaries. It uses no bounded-moment assumption on the state.

## Replay

The companion verifies the two inputs and checks the mass of the log profile below representative frequency cutoffs, including numerical Fourier leakage for profiles supported on opposite sides of a cutoff. The proof gives the estimates for all sharp families. The spectral fixtures use finite triangular profiles at separated physical widths.

~~~sh
python3 -B ch39-radiation-window-sharp-weak-limit.py
~~~

[Sharp continuum gap rate](https://github.com/the-omega-institute/trureturing-experiments/blob/cb2559750c560b714b32870fde58f4b9f6d67dcb/experiments/quantum-geometry/radiation-window-gap-rate/README.md) · [Joint radiation-window limits](https://github.com/the-omega-institute/trureturing-experiments/blob/063aeed4441300911cbe53b90b2bad0a77055edf/experiments/quantum-geometry/radiation-window-joint-rate/README.md)
