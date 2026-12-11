# Separated signed high-oscillator band

The bound \(C\log(2+R)/R\) applies to the normalized \(p\)-derivative
of the band sum for each of the longitudinal energy and potential
observables. It applies to exactly the signed modes in
\[
B_R=\{n\in\mathbb Z^3:R/4\le |n_1|\le R/3,\quad
             R/256\le |n_k|\le R/128\ (k=2,3)\}.
\]
All inequalities are inclusive, even for real \(R\). Count each signed entry
once and keep the normalization \(R^{-3}\). The observables are even in
each coordinate, so the signed sum is eight times the positive-octant sum.
The band is inside the unweighted sphere \(0<|n|\le R\). The plane \(n_1=0\)
has separate estimates. The off-plane sphere outside \(B_R\) requires its own
derivative control, including the parts of the high sector with small
transverse coordinates, with larger longitudinal coordinates or near the
spherical boundary. The sign criterion for arbitrarily shrinking gaps in the full
off-plane sum still requires a whole-sector Lipschitz estimate.

## Physical premises and derivative

Use the bare minimally coupled same-ray prescription with
\(S=v_* =a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\),
and transverse ray momentum \((1,0)\). Fix a sufficiently large real \(R\)
and the affine label \(\zeta\in[1,2]\). Vary \(p=\ell R\in[1,2]\). Put

\[
\begin{gathered}
\ell=p/R,\quad \nu=1-3\ell/2,\quad L=1/\nu,\quad J=+\sqrt{4(L^2-1)/3},\\
r=1-\ell/2,\quad d=2-\ell,\quad y=\sqrt{L^2+3x^{2/3}},\quad
g=(y+L)/(2L),\quad f(x)=g(x)^\nu,\quad c=1/f(1),\\
\lambda=c^2/L,\qquad a_{\rm geom}=c x^{\ell/2}f(x),\qquad b_{\rm geom}=x/a_{\rm geom}^2 .
\end{gathered}
\]

At each charge set \(x_c=(\ell/(R\lambda))^{1/\ell}\) and choose the longitudinal
ray momentum \(m=\beta(x_c)\), where \(\beta(x)=x^\nu/(c^3 f(x)^3)\).
Use the exact inverse slice \(x_R\) defined by \(\Xi_\ell(x_R)=\zeta\),
where \(\Xi_\ell(x)=\xi_\ell(x)/\xi_\ell(x_c)\) and
\[
\frac{d\xi_\ell}{dx}=\frac{x^{d-1}(L/y)f^{-2}}
 {c^2 Lm\sqrt{1+(\beta(x)/m)^2}},\qquad \xi_\ell(0)=0 .
\]
This choice gives \(b_c=1\) for \(b_R=\lambda R x_R^\ell/\ell\).
The slow window is \(1\le R x_R^\ell/\ell\le R^{1/4}\). With \(\tau=x_R/x_c\),
the integrals defining \(\Xi_\ell\) have the common density, after cancellation
of constants,
\[
\frac{t^{d-1}(L/y(x_c t))\,f(x_c t)^{-2}}
     {\sqrt{1+t^{2\nu}[f(x_c)/f(x_c t)]^6}}.
\]
The numerator ends at \(\tau\) and the denominator at \(1\). The inverse stays
in a positive compact interval. Differentiating the density at fixed \(t\)
gives \(O(R^{-1}t^{11/12}(1+|\log t|))\) on \(0<t\le1\) and \(O(R^{-1})\)
on the remaining compact interval. Positivity at the upper limit gives
\(\partial_p\tau=O(R^{-1})\), \(\partial_p\log x_R=O(R\log R)\), and
\(\partial_p b_R=O(R^{-1})\) since \(b_R=\tau^\ell\).

For \(h=|n_1|>0\) and \(K_n^2=n_2^2+n_3^2\), prepare at \(x=1\), where the two
physical radii are 1. With \(u=\sqrt L\,\chi\), \(u'=\Pi/\sqrt L\) and primes
in \(T\) with \(dT/d\log x=L/y\), use
\[
u''+q u=0,\quad q=q_L+q_T,\quad
q_L=(h\lambda)^2x^{2\ell}f^4,\quad q_T=(K_n/(Lc))^2x^{2r}f^{-2},\quad
(u,u')_*=\frac{(1,-i\omega_*)}{\sqrt{2\omega_*}},\qquad \omega=\sqrt q .
\]
The physical data \((\chi,\Pi)_*\) for each mode are fixed in \(p\). The same
instantaneous prescription is used for each ray and slice at a given charge.
In the \(p\)-derivative, \(R,\zeta,n\) are fixed and \(m,x_c,x_R\) follow the
above rules. The derivative of \(x_R\) is
\(-(\partial_\ell\Xi_\ell)/(R\,\partial_x\Xi_\ell)\) at \(x_R\), including the
prescribed momentum dependence.

At \(x_R\), put
\[
e_L=(\pi/\ell)(|u'|^2+q_L|u|^2),\qquad
e_V=(\pi/\ell)(q_L-q_T/2)|u|^2 .
\]
Use \(\mathcal F_V(Z)=F_L(Z)=(\pi^2/4)Z^2|H_0^{(2)}(Z)|^2\) and
\(\mathcal F_L(Z)=F(Z)=F_L(Z)+(\pi^2/4)Z^2|H_1^{(2)}(Z)|^2\).
For \(j=L,V\), the estimate is
\[
\sup_{p,\zeta\in[1,2]}
\left|R^{-3}\sum_{n\in B_R}\partial_p
\bigl[e_j(n;p,\zeta)-\mathcal F_j(b_R h/R)\bigr]\right|
\le C\log(2+R)/R .
\]
Here \(C\) and the sufficiently-large-\(R\) threshold are uniform in \(p,\zeta\).
The same derivative estimate holds for the band sum of \(e_j\) because the
kernel derivative contributes \(O(R^{-1})\). Integrating at the same \(\zeta\)
gives \(C|p_2-p_1|\log(2+R)/R\) for the two-point band residual.

## Hankel matching and phase guards

Set \(s=\log x\), \(x_m=R^{-24}\), \(s_m=\log x_m\). The conformal argument
is \(z=h\lambda x^\ell E_g(x)/\ell\), with
\(E_g=\ell\int_0^1 t^{\ell-1}F_g(xt)^{-1}dt\) and \(F_g=(y/L)f^{-2}\).
At \(x_R\), \(z\) is bounded above and away from zero and \(\partial_p z=O(R^{-1})\).
The exact current-one state \(v\) is initialized at that moving slice by the
Hankel column \(G_-=\sqrt{\pi z}\,H_0^{(2)}(z)/2\) and its \(z\)-derivative in
\(W_L=\sqrt{\omega_L}\,u\), where \(\omega_L=\sqrt{q_L}\). In that state the
longitudinal equation has potential \(1+1/(4z^2)+\mathcal R/h^2\).
The residual is \(O(x^{2-3\ell}+R^{-2}x^{2/3-2\ell})\) for \(x\le x_m\).
Integrating against \(z_s\,ds\) costs
\(O(Rx_m^{2-2\ell}+R^{-1}x_m^{2/3-\ell})=O(R^{-15})\). The differentiated
cost is \(O(R^{-13})\), including the moving lower limit. The latter is
smaller than any power of \(1/R\) since \(x_R\le e^{-c_0 R\log R}\).

On \([s_m,0]\), use \(t_s=\omega L/y\) and the optical state
\(U=\sqrt\omega\,u\). Its potential is \(1+V\), with
\(V=3(\omega')^2/(4\omega^4)-\omega''/(2\omega^3)\).
Write \(j_{\rm opt}=\sqrt{1+V}\), \(a_{\rm opt}=(2j_{\rm opt})^{-1/2}\),
and \(\Phi(s)=\int_{s_m}^s j_{\rm opt}t_s\,ds\). The conjugate columns
\(a_{\rm opt}e^{\mp i\Phi}\) have residual \(a_{{\rm opt},tt}/a_{\rm opt}=O(R^{-4})\).
Take \(e^{-i\Theta}=(G_-(z_m)/|G_-(z_m)|)e^{-i\Phi(0)}\) with \(z_m=z(x_m)\).
The optical coefficient flow costs \(O(R^{-3}\log R)\), with differentiated
cost \(O(R^{-3}\log^3 R)\) from \(\partial_p\Phi=O(\log^2 R)\).
At \(x_m\), \(z_m\asymp R^2\) and \(\partial_p z_m=O(R^2)\). The Hankel
column after removing its unit phase matches the optical column to
\(O(R^{-4})\), with derivative \(O(R^{-2})\) from the large-\(z\) expansion.
Thus the phase-factored preparation coefficients have errors of order
\(R^{-3}\log R\), with derivatives of order \(R^{-2}+R^{-3}\log^3 R\).
The instantaneous optical state at preparation is
\((1,-i+\omega'_*/(2\omega_*^2))/\sqrt{2}\). Let \(A_*,B_*\) be its
coefficients in the optical columns with the column phases removed. The
current gives \(|A_*|^2-|B_*|^2=1\). Set
\(D_j=e_j(v)\) and \(C_j=(\pi/\ell)(v'^2+q_Lv^2)\) for \(L\), or
\(C_j=(\pi/\ell)(q_L-q_T/2)v^2\) for \(V\). The observable reads
\[
e_j=D_j(1+2|B_*|^2)+2\operatorname{Re}(e^{2i\Theta}A_*\overline{B_*}C_j)+E_j .
\]
Here \(B_*=O(R^{-1})\), \(\partial_p\Theta=O(R^2)\), and
\(\partial_p E_j=O(\log(2+R)/R)\) per mode. The \(R^2\) phase derivative
times the \(O(R^{-3}\log R)\) coefficient error gives this logarithmic scale.
The pure Hankel diagonal \(D_j\) agrees with its kernel in value and
derivative up to errors smaller than every inverse power of \(R\).
Differentiation of \(2D_j|B_*|^2\) costs \(O(R^{-3})\). The differentiated
reflection amplitude \(a_j=(\partial_p+2i\partial_p\Theta)(A_*\overline{B_*}C_j)\)
has bounds \(O(R),O(1),O(R^{-1})\) for its value, first transverse derivatives,
and mixed second derivative, respectively.

Use the enlarged positive box
\[
h/R\in[1/5,3/8],\qquad n_k/R\in[1/512,3/256]\quad (k=2,3).
\]
Its squared radius ratio is at most \(4617/32768<1\). For \(R\ge1024\) it
contains the integer band padded by two steps in either transverse coordinate.
For the phase magnitude guard use \(0<\ell\le1/12\), \(L/y\in[1/2,1]\),
\(L\in[1,8/7]\), \(c\in[2/3,1]\), \(\lambda\in[7/18,1]\) and \(f\in[1,3/2]\).
The main integral for \(\partial_{n_k}\Theta\) is
\(\int_{s_m}^0 (L/y)\partial_{n_k}\omega\,ds\), with uniform error
\(O(R^{-2}\log R)\). The Hankel phase at \(x_m\) is independent of \(n_2,n_3\).
The integral is positive. On \([1/2,1]\), \(\omega/R\le225/256<1\),
\(\partial_{n_k}\omega=n_k x^{2r} f^{-2}/((Lc)^2\omega)\), and the interval in
\(s\) has length \(\log 2\ge1/2\). The resulting lower bound is
\[
g_0=(1/2)(1/512)(7/8)^2(1/4)(4/9)(1/2)=49/1179648 .
\]
For the upper bound use \(\omega\ge h\lambda x^\ell f^2\). This bounds
the integral by \((81/14)(n_k/h)/(2-2\ell)\le U_0=3645/19712\).
Take \(R\) large enough that the uniform correction is at most \(g_0/2\).
Integrating along each forward unit step in the enlarged box gives
\[
g_0\le 2(\Theta(n+e_k)-\Theta(n))\le 2U_0+g_0<1 .
\]
In particular the distance to \(2\pi\mathbb Z\) is at least \(g_0\), and
\(\big|e^{2i(\Theta(n+e_k)-\Theta(n))}-1\big|\ge g_0/2\).
Transverse phase derivatives of total order \(m=1,2,3\) are \(O(R^{1-m})\).
The leading integral uses at least one factor \(x^{2r-2\ell}\) from
differentiating \(\sqrt{1+q_T/q_L}\) in scaled transverse variables, so it
is bounded by \(CR^{1-m}\int_{s_m}^0 x^{2r-\ell}ds\). The optical correction
costs \(O(R^{-1-m}\log R)\). Hence the reciprocal increments have size
\(O(1)\), first differences \(O(R^{-1})\) and mixed second differences \(O(R^{-2})\).

## Summation by parts

Use positive longitudinal rows \(\lceil R/4\rceil\le h\le\lfloor R/3\rfloor\).
With \(\delta=1/256\), set \(a=\lceil\delta R\rceil\), \(b=\lfloor2\delta R\rfloor\).
For each such row let \(w=a_j\,\mathbf 1_{[a,b]^2}\), with zero extension.
Write \(E(n)=e^{2i\Theta(n)}\),
\(D_k(n)=E(n+e_k)/E(n)-1\), and
\(\Delta^-_k u(n)=u(n)-u(n-e_k)\). In each direction \(E=D_k^{-1}(E(\cdot+e_k)-E)\),
so shifting the summation index introduces one minus sign. Applying this
first in \(n_2\) and then in \(n_3\) gives the exact row identity
\[
\sum wE=\sum \Delta^-_3\!\left[D_3^{-1}\Delta^-_2(wD_2^{-1})\right]E .
\]
The inner difference is supported on \([a,b+1]\times[a,b]\). The outer
difference is supported on \([a,b+1]^2\). The middle factor \(D_3^{-1}\)
is evaluated on the inner support and shifts with it in the outer difference.
All products with zero weights are extended by zero.

| Part of the final support | Number of points, \(M=b-a+1\) | Bound per point |
| --- | ---: | ---: |
| Both coordinates in \([a+1,b]\) | \((M-1)^2\) | \(O(R^{-1})\) |
| One coordinate in \(\{a,b+1\}\) | \(4(M-1)\) | \(O(1)\) |
| Both coordinates in \(\{a,b+1\}\) | \(4\) | \(O(R)\) |

The bounds follow from the discrete product rule for the amplitude and
reciprocals. The row has \(\ell^1\) bound \(O(R)\). There are \(O(R)\)
longitudinal rows and eight copies, so the differentiated reflection
contributes \(O(R^{-1})\) after \(R^{-3}\) normalization. Adding the
per-mode differentiated errors on the \(O(R^3)\) signed entries gives
the stated band estimate.

## Exact replay

Run with Python 3.8 or later and its standard library.

```sh
python3 -B oblique-signed-oscillator-band-check.py
python3 -B oblique-signed-oscillator-band-check.py | diff -u oblique-signed-oscillator-band-check.txt -
```

The replay uses Gaussian rationals with unit phases formed by the Cayley
transform and a mixed transverse term. It checks the rational guard
constants and matching exponents, rejects resonant or out-of-range
phase increments, and checks both Abel signs, the shifted corners and
reciprocal differences. It exercises both ends of the longitudinal range
at four cutoffs, including a noninteger cutoff. The synthetic phases and
amplitudes exercise the exact lattice algebra. The physical oscillator
bounds above use the analytic matching estimates.

## Model sources

The oscillator and common-label assumptions are developed in
[Moving cutoff](moving-cutoff.md), [Slow Hankel regime](slow-hankel.md),
and [Oblique borderline](oblique-borderline.md). The sign comparison
uses [Compact monotonicity](oblique-compact-monotonicity.md) and
[Compact remainder](oblique-compact-remainder.md).
