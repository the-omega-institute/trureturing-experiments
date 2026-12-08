# The graph of smooth planar radiation transfer

A smooth time window makes the first-order planar marked radiation transfer a Fock vector on each finite occupation input. Its squared one-to-two output can still grow with the incoming momentum. For a nonzero window supported within one mismatch period, the sharp growth has three possibilities, \(K^8\), \(K^6\log K\), and \(K^6\), depending on two time moments. Longer windows can cancel the last contribution. [Research issue #2191](https://github.com/the-omega-institute/trureturing-experiments/issues/2191) · [Finite transfer](https://github.com/the-omega-institute/trureturing-experiments/pull/2189) · [Hard-endpoint calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2192)

## Ordered amplitudes

Use the marked ADM radiation barotrope at positive conformal time \(t=\eta-\eta_{\rm B}\), \(a=a_{\rm rad}t\), \({\cal H}=1/t\), and \(c=1/\sqrt3\), in the same fixed linear curvature chart. Let \(f\in C_c^\infty((0,\infty);\mathbb R)\) multiply the time-dependent cubic and put \(F_j=\int_0^\infty t^j f(t)\,dt\). The coordinate torus has volume \({\cal V}=(2\pi)^3\), the curvature chart uses \(L=(3M c a_{\rm rad})^{-1}\), and we put
\[
 P_*=\frac{M^2a_{\rm rad}^2 L^3}{4c^{7/2}\sqrt{2{\cal V}}}.
\]
For incoming \(K\in\mathbb N\) and outgoing \(p,q>0\) with \(p+q=K\), the time-integrated ordered entry is
\[
 C_{p,q}=\frac{P_*}{\sqrt{Kpq}}
 \left[c^2 x(4F_{-1}-5c^2 xF_1)
      +\tfrac32 i c^3 Kpq(F_0-xF_2)\right],\qquad x=K^2-pq .
\]
The same-direction contribution is \(B_{\rm s}(K)=2\sum_{p=1}^{K-1}|C_{p,K-p}|^2\). This normalization includes the repeated-daughter entry, since its occupation matrix element has magnitude \(\sqrt2\,|C_{p,p}|\).

The mixed-direction pairs are \(p=K+n,\ q=-n\), \(n\ge1\). Set \(X=K(K+n)\) and \(J=ic\). The full ordered vertex at time \(t\) is
\[
 A_{K;K+n,-n}(t)=\frac{P_*t^2}{\sqrt{nX}}\bigl[a_n X^2+b_n X+d_n\bigr],
\]
\[
 \begin{split}
 a_n&=-5{\cal H}/9-n^2/(9{\cal H})+Jn/18,\\
 b_n&=4{\cal H}^3/3-19{\cal H}n^2/9-n^4/(9{\cal H})
       +J(7{\cal H}^2 n/2-5n^3/18),\\
 d_n&=4{\cal H}^3 n^2/3-5{\cal H}n^4/3
       +J(11{\cal H}^2 n^3/3-5n^5/9).
 \end{split}
\]
To obtain the bracket, use the unreduced trace-row jet from the mixed-direction calculation. In each polarized term apply the spatial multipliers \(J(-K,K+n,-n)\) and the temporal multipliers \(J(K,-K-n,-n)\). With the three polarization amplitudes independent, the field factors \(u\) and \(w\) are each obtained by applying the temporal multiplier minus \(2{\cal H}\) and \({\cal H}\), respectively. In a derivative of the quadratic trace, apply the sum of the two spatial multipliers. Sum the six assignments of labels with factor \(1/2\) and collect, using \(J^2=-1/3\). The \(K\)-dependent terms group as a quadratic in \(X\). This representation gives the coefficient at fixed negative daughter \(n\) while retaining the \(n^5\) bracket at fixed \(K\). [Raw trace-row cubic](https://github.com/the-omega-institute/trureturing-experiments/pull/2185)

Define \(\alpha_n=\int f t^2\overline{a_n} e^{2icnt}dt\), and \(\beta_n,\gamma_n\) with \(b_n,d_n\) in place of \(a_n\). All three sequences decrease faster than any power of \(n\). Each coefficient is a finite sum of Fourier samples of \(f\) times powers of \(t\), multiplied by polynomials in \(n\). The smooth support is separated from zero volume. The contribution of the two distinct orderings to the transfer into the normalized pair is
\[
 -\frac{2iP_*}{\sqrt n}\bigl[
     X^{3/2}\alpha_n+X^{1/2}\beta_n+X^{-1/2}\gamma_n\bigr].
\]
The corresponding sum of squared norms is \(B_{\rm m}(K)\). After scaling by \(K^{-6}\), dominated convergence gives
\[
 \lim_{K\to\infty}K^{-6} B_{\rm m}(K)
   =4P_*^2\sum_{n\ge1}\frac{|\alpha_n|^2}{n}.
\]
For domination use \(1\le X/K^2=1+n/K\le1+n\) and the rapid decay. If all \(\alpha_n=0\), the same formula for the lower powers bounds \(B_{\rm m}(K)\) by \(O(K^2)\).

## The three short-window cases

If \(F_2\ne0\), the imaginary term in \(C_{p,q}\) determines the leading \(K^8\) squared norm. At \(p/K\to z\in(0,1)\), its squared scaling integrand is \(z(1-z)[1-z(1-z)]^2\). The integral on \([0,1]\) is \(3/28\). The real part is at most \(O(K^6\log K)\), using \(pq=p(K-p)\) in the denominator and a harmonic sum at the endpoints. The mixed contribution is \(O(K^6)\). Thus
\[
 \lim_{K\to\infty}K^{-8}\bigl(B_{\rm s}(K)+B_{\rm m}(K)\bigr)
   =\frac{27}{56}c^6P_*^2 F_2^2 .
\]
If \(F_2=0\) and \(F_1\ne0\), the real term containing \(x^2F_1\) gives
\[
 \lim_{K\to\infty}\frac{B_{\rm s}(K)+B_{\rm m}(K)}{K^6\log K}
   =100c^8 P_*^2 F_1^2 .
\]
Indeed for \(1\le p\le K/2\), its squared modulus divided by \(K^6\) is
\(25c^8P_*^2F_1^2[1-z(1-z)]^4/(p(1-z))\) with \(z=p/K\). Replacing the smooth factor by its endpoint value one incurs \(O(1)\) in the sum. Both endpoints and the ordered weight give the factor four. The \(F_{-1}\) term and its cross term contribute only \(O(K^4\log K)\), the imaginary \(F_0\) term is \(O(K^4)\), and mixed pairs contribute \(O(K^6)\).

If \(F_1=F_2=0\), the same-direction contribution is at most \(O(K^4)\). Use \(\widehat h(s)=\int h(t)e^{ist}dt\). Integration by parts gives
\[
 \alpha_n=\tfrac19\,\widehat{\mathcal L f}(2cn),\qquad
 \mathcal L f=\tfrac34(t^3f)''+\tfrac14(t^2f)'-5tf
 =\tfrac34 t^3 f''+\tfrac{19}{4}t^2 f'.
\]
Consequently
\[
 \lim_{K\to\infty}K^{-6}\bigl(B_{\rm s}(K)+B_{\rm m}(K)\bigr)
 =\frac{4P_*^2}{81}\sum_{n\ge1}\frac{|\widehat{\mathcal L f}(2cn)|^2}{n}.
\]
If \(f\ne0\) has support in a closed positive-time interval of length at most \(T=\pi/c\), the constant is positive. If all positive harmonics vanish, the negative harmonics vanish by reality. The \(T\)-periodization of \(\mathcal L f\) is then constant by uniqueness of Fourier series. It is zero at a phase outside the support. At exact length \(T\), use the class of the two endpoints, where smoothness forces all derivatives to vanish. Thus \(\mathcal L f=0\) on the support interval. Uniqueness of the differential equation with the vanishing boundary data forces \(f=0\), a contradiction.

## Longer windows can cancel the mixed leading term

In any positive-time interval of length strictly greater than \(T\), choose an interval \(I\) for which \(I\) and \(I+T\) are disjoint and lie inside it. Put \(g(t)=\phi(t-T)-\phi(t)\), where \(\phi\) is smooth and supported inside \(I\). Choose \(\phi\) so that
\[
 \int\phi=0,\qquad \int t^{10/3}g=0,\qquad \int t^{-2}g=0,\qquad
 \int t^{-1}g\ne0.
\]
These requirements are compatible. The four linear functionals on \(\phi\) have kernels given by \(1\) and the three functions \((t+T)^s-t^s\), \(s=10/3,-2,-1\). They are independent on \(I\). An analytic identity on \(I\) would extend to \((0,\infty)\); as \(t\downarrow0\), the distinct poles first force the coefficients of the negative powers to zero, and the remaining positive-power difference is nonconstant.

Solve \(\mathcal L f=g\) by
\[
 f'(t)=\tfrac43 t^{-19/3}\int_0^t s^{10/3}g(s)\,ds
\]
with \(f\) zero before the support. The first weighted moment makes \(f'\) vanish past the support. The second makes the integral of \(f'\) vanish, by reversing the order of integration. Thus \(f\) is compactly supported in the given positive-time interval. Since the periodization of \(g\) vanishes, all \(\alpha_n\) vanish. Also \(\int g=0\), \(\int tg=T\int\phi=0\), and
\[
 \int t^r\mathcal L f(t)\,dt=\tfrac14(r+2)(3r-10)F_{r+1}.
\]
Taking \(r=0,1,-1\) gives \(F_1=F_2=0\) and \(F_0\ne0\). The resulting mixed norm is \(O(K^2)\), while the imaginary resonant term has sharp squared norm \(\tfrac34 c^6P_*^2F_0^2 K^4\). This constructs a nonzero window wider than one period whose squared weight grows as \(K^4\).

When \(F_1=F_2=0\) and every \(\alpha_n=0\), the same expressions give the remaining cases. When \(F_0=0\) and \(F_{-1}\ne0\), the resonant endpoint sum gives \(64c^4P_*^2 F_{-1}^2 K^2\log K\). When all four moments vanish the same-direction column is zero. Dominated convergence then gives a sharp \(K^2\) squared norm with coefficient \(4P_*^2\sum|\beta_n|^2/n\) if this sum is positive. If \(\beta_n=0\) as well, the squared norm is \(O(K^{-2})\), with the leading coefficient of \(K^{-2}\) given by \(4P_*^2\sum|\gamma_n|^2/n\).

## Projected graph domain

For distinct incoming momenta the outgoing two-particle spaces are orthogonal by total momentum. Reflection of the planar axis gives the same weights for both signs of the incoming momentum. The closure of the projected one-to-two operator on finitely supported states has domain
\[
 \left\{\psi:\sum_{K\ne0}\bigl(B_{\rm s}(|K|)+B_{\rm m}(|K|)\bigr)
                                  |\psi(K)|^2<\infty\right\}
\]
inside the one-particle space. For the three short-window cases this is the domain given by the squared weights \(K^8\), \(K^6\log(2+|K|)\), and \(K^6\), respectively. The longer window constructed above realizes the smaller \(K^4\) graph weight. The result concerns a projected first-order transfer in the planar model. The common domain for nonlinear evolution and the extension to nonplanar scalar and tensor modes remain open.

## Replay

    python3 -B ch39-marked-radiation-smooth-graph.py

The replay uses NumPy and SciPy. It checks four independent trace polarizations and computes the limits by quadrature on smooth profiles. For the logarithmic case it compares the chiral slope and the mixed \(K^6\) component separately. The translated profile checks its three moment conditions and its sampled harmonics numerically before taking the analytically vanishing quantities as zero in the high-momentum sum. The harmonic residual is \(6.83\times 10^{-12}\). The largest short-window limits differ from their target ratios by at most \(0.46\%\), and the largest translated-window limit differs by \(0.029\%\).
