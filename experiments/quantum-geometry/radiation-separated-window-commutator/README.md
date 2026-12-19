# Sharp commutator bound for separated radiation windows

For the logarithmic FLRW energy fluctuation limit, two disjoint positive time windows can have zero symmetric covariance and a nonzero commutator. Measure the commutator by the dimensionless ratio
\[
 {\cal C}(g,h)=\frac{|\operatorname{Im}K(g,h)|}
        {\sqrt{K(g,g)K(h,h)}} ,
\]
where \(K\) is the limiting ordered covariance in the reference normalization. The supremum over strictly separated, smooth nonnegative unit-mass windows is one. Every fixed pair has ratio less than one. The sharp result concerns the normalized fluctuation observables. The limiting ordered characteristic functions retain the corresponding phase.

## An upper bound from separated support

In the coordinate \(z=4\sqrt{\sigma}\), define \(q_g(z)=g(\sigma)/(4\sigma^2)\) and \(b_g=q_g'+q_g/z\). Conversely every compactly supported nonnegative smooth \(q_g\) on the positive axis gives a window by \(g(\sigma)=4\sigma^2q_g(4\sqrt{\sigma})\). Multiplying either window by a positive constant leaves \({\cal C}\) unchanged, so each can be given unit mass at the end. The preceding fluctuation calculation gives
\[
 K(g,g)=\frac{\|b_g\|_2^2}{\pi},\qquad
 \operatorname{Im}K(g,h)=\frac1{\pi^2}
     \int\!\!\int \frac{b_g(z)b_h(w)}{w-z}\,dz\,dw
\]
for strictly ordered disjoint supports, with \(g\) earlier.

Fix any point \(z_0>0\) between the supports, and use distances \(x=z_0-z\) and \(y=w-z_0\). Extend the two reflected profiles by zero to the positive axis. Their bilinear integral is the pairing with the Carleman operator \(C\) with kernel \(1/(x+y)\). The coordinate transformation \(Uu(s)=e^{s/2}u(e^s)\) is unitary on \(L^2\), and \(UCU^{-1}\) is convolution by \(k(s)=1/(2\cosh(s/2))\). This positive kernel has integral \(\pi\), so \(\|C\|\le\pi\). For any nonzero \(L^2\) input the inequality in \(\|Cu\|_2\le\pi\|u\|_2\) is strict. Indeed, the Fourier multiplier of the kernel has absolute value strictly smaller than \(\pi\) at every nonzero frequency, by strict triangle inequality for the varying Fourier phase on an interval. An \(L^2\) Fourier transform cannot be supported on the remaining single point. This proves \({\cal C}(g,h)<1\). [Carleman operator and its spectrum](https://arxiv.org/abs/1210.5709)

For windows enclosed in intervals of lengths \(A,B\) in the \(z\) coordinate, separated by distance \(d>0\), a second bound comes from the Hilbert–Schmidt norm of the restricted integral kernel:
\[
 {\cal C}(g,h)
 \le\frac1\pi\sqrt{\log\!\frac{(d+A)(d+B)}{d(d+A+B)}} .
\]
The expression under the square root is the integral of \(1/(d+x+y)^2\) over the rectangle \((0,A)\times(0,B)\). This gives a scale-dependent bound, including when normalization to unit-mass windows changes the individual variances.

## Near saturation by positive windows

Fix \(z_0>0\) and \(0<R<z_0/4\). Let \(\psi_n\) be a nonnegative smooth cutoff on the real line equal to one on \([\log R-n,\log R-1]\), supported in \((\log R-n-1,\log R)\), and bounded by one. Use translated fixed transition profiles at the ends. Put \(f_n(x)=x^{-1/2}\psi_n(\log x)\) and \(v_n=f_n/\|f_n\|_2\). Thus \(\|f_n\|_2^2=n+O(1)\). In logarithmic distance the normalized autocorrelation obeys
\[
 \int (Uv_n)(s)(Uv_n)(s-u)\,ds\longrightarrow1
\]
for each fixed \(u\), by the length of overlap of the two plateaus. Its absolute value is bounded by one. Dominated convergence against the convolution kernel \(k\) yields \(\langle v_n,Cv_n\rangle\to\pi\).

To realize these profiles through nonnegative physical windows, choose a nonnegative smooth \(r\) of unit integral supported in \((R,2R)\). Put \(c_n=\int v_n\,dx\) and
\[
 Q_n(x)=\int_0^x [v_n(y)-c_n r(y)]\,dy .
\]
The two terms have ordered supports and equal integrals, so \(Q_n\ge0\), with \(Q_n\) smooth and supported in the positive interval below \(2R\). Further, \(0\le Q_n\le c_n=O(n^{-1/2})\), since \(\int_0^R x^{-1/2}dx\) is finite. Place \(q_g(z_0-x)=Q_n(x)\) and \(q_h(z_0+y)=Q_n(y)\). Both have a positive distance from the interface at each finite \(n\). Their actual profiles in distance coordinates are
\[
 b_g(z_0-x)=-v_n(x)+c_n r(x)+Q_n(x)/(z_0-x),
 \qquad
 b_h(z_0+y)=v_n(y)-c_n r(y)+Q_n(y)/(z_0+y).
\]
The difference from the indicated signed \(v_n\) is \(O(n^{-1/2})\) in \(L^2\), using bounded support and \(z_0-2R>0\). The profiles have norms tending to one, and their Carleman pairing tends to \(-\pi\) by the operator bound. Recover positive windows from each \(q\) and normalize their masses. The supports remain separated, the symmetric covariance is zero, and \({\cal C}\to1\).

Thus the commutator of the limiting normalized fluctuation pair can approach the value that saturates its covariance uncertainty bound, while the time supports stay disjoint for each pair. The construction first takes the energy-fluctuation limit at each fixed pair of windows, then varies those windows. A simultaneous limit with shrinking gaps would require estimates uniform over the changing test functions.

## Replay

The companion verifies the pinned fluctuation source, checks the restricted integral, and evaluates the Carleman pairing of five log plateaus. [Ordered fluctuation limit](https://github.com/the-omega-institute/trureturing-experiments/blob/f89db38f6f54375d3be22911d515251ac690d82a/experiments/quantum-geometry/radiation-log-endpoint-window-variance/README.md)

~~~sh
python3 -B ch39-radiation-separated-window-commutator.py
~~~
