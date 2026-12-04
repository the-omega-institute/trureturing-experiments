# Even boundary phases in the length-ten CM form

The original support is \(I=(-5,5)\). The shifted target is the complete signed form minus \((17/2)\|Q_{2048}f\|^2\) on \(Q_{256}L^2(I)\), with \(Q_m\) denoting the complement of cell averaging. The following bounds concern the certificate obtained by clipping the Fourier multiplier on the circle of period \(20\) at a value \(d>17/2\), with the full correction from the circle to the interval included.

| Range of \(\theta\) | Ceiling for \(d\) | Negative margin at the ceiling |
| --- | --- | --- |
| \(\lvert\theta\rvert\le\pi/8\) | \(10\) | \(1584957/10^8\) |
| \(\lvert\theta\rvert\le\pi/4\) | \(9\) | \(8799957/10^8\) |
| \(\lvert\theta\rvert\le\pi/2\) | \(1703/200\) | \(27457/10^8\) |

The \(17/2\) lower bound for the full original form remains open. The interval calculation retains all \(322\) signed arithmetic terms, the three primitive corrections, \(2048\) individual Gamma terms and the complete Gamma tail. [Original inputs and verifier](https://gist.github.com/AlyciaBHZ/ec3539108f1a62efe950c8e4c3fbee19/403436f14472491791af66009a6bed95dc40b3aa) · [Book research issue](https://github.com/the-omega-institute/trureturing-books/issues/5917) · [Formalization research issue](https://github.com/the-omega-institute/trureturing/issues/38306)

## Interval-to-circle comparison

Extend \(f\) by zero to a centered interval of length \(20\) and use the twist \(F(x+20)=e^{i\theta}F(x)\). Every signed shift has magnitude less than \(10\), so no image of the translated support meets the original interval. The twisted Fourier multiplier for the circle form is the signed symbol \(\ell(t)=a_0+\tau_0(t)+\sum_n a_n\cos(t\log n)\).

For \(a=j+1/2\), the Gamma term on the line has the quadratic form of \(2I/a\) minus the kernel \(e^{-a\lvert x-y\rvert}\). Summing its nonzero images gives the correction of the line form relative to the circle form, with kernel
\[
c_a e^{ax}e^{-ay}+\overline{c_a}e^{-ax}e^{ay},
\qquad
c_a=\frac{e^{-20a+i\theta}}{1-e^{-20a+i\theta}}.
\]
On even tests, reflection equates the two exponential moments. The quadratic correction is therefore \(2\operatorname{Re}(c_a)|\langle e^{a\cdot},f\rangle|^2\). It is nonnegative for every \(a\) whenever \(\cos\theta\ge e^{-10}\).

For cells of width \(h=10/m\), direct integration over each cell gives
\[
\frac{\|Q_m e^{\pm a\cdot}\|^2}{\|e^{\pm a\cdot}\|^2}
=1-\frac{\tanh(ah/2)}{ah/2}
\le\frac{a^2h^2}{12}.
\]
The inequality follows from \(\tanh v\le v\) and differentiation of \(\tanh v-v+v^3/3\) for \(v\ge0\). Using \(\|e^{\pm a\cdot}\|^2=(e^{10a}-e^{-10a})/(2a)\) and the geometric sum, the absolute full correction on \(Q_m\) for any unit vector is at most
\[
\frac{h^2 e^{-5}(1+e^{-10})}{24(1-e^{-10})^3}.
\]
The bound is less than \(43/10^8\) for \(m=256\). Without projecting, the terms are summably bounded by \(e^{-10a}/[a(1-e^{-20a})]\), so the line and circle Gamma forms have the same domain on supported vectors by passage from the finite positive Gamma sums.

## Witness and rational inequalities

Take \(k=370688\) and \(f(x)=\sqrt{2/10}\cos(2\pi kx/10)\) on \(I\). It is even and has \(181\) whole periods per \(2048\)-cell, so \(Q_{2048}f=f\) and \(Q_{256}f=f\). The zero extension belongs to the Gamma form domain because its Fourier coefficients decay as \(O(1/|j|)\).

The circle Fourier grid splits into two shifted orthonormal bases on \(I\), each with weight \(1/2\) on the zero extension. One basis has shift \(q=\theta/(4\pi)\) in units of \(2\pi/10\). The coefficients of \(f\) at its two members indexed by \(\pm k\) have the form
\[
\frac{\operatorname{sinc}(\pi q)+\operatorname{sinc}(\pi(q\pm2k))}{\sqrt 2},
\qquad
\operatorname{sinc}(z)=\frac{\sin z}{z},\quad\operatorname{sinc}(0)=1.
\]
The bound \(\operatorname{sinc}(\pi q)\ge 1-(\pi q)^2/6\) and the side-lobe bound \(|q|/(2k-|q|)<10^{-6}\) give squared coefficient lower bounds \(497/1000\), \(49/100\) and \(47/100\) in the three angle ranges.

In the first two ranges the paired symbol values have mean less than \(139/20\) and \(39/5\), respectively. For \(\delta=|\theta|/20\), average the signed trigonometric terms at \(t_*+\delta\) and \(t_*-\delta\), where \(t_*=2\pi k/10\). Each term becomes \(a_n\cos(t_*r_n)\cos(\delta r_n)\). The degree-two Taylor polynomial and the absolute degree-four remainder give the mean bound, with monotonicity of \(\tau_0\) used for the Gamma upper endpoint.

In the third range the nearer frequency in absolute value has symbol less than \(169/20\). The signed trigonometric part has second derivative greater than \(420\) on sixteen interval boxes covering \([t_*-\pi/40,t_*]\), so its value is bounded by the larger of its endpoint upper bounds. Monotonicity gives a Gamma upper endpoint at \(t_*\).

For a paired mean bound \(B\) and coefficient bound \(\mu\), the shifted clipped trial including the full interval correction is at most \(d-17/2-\mu(d-B)+43/10^8\). With one sample the bound is \(d-17/2-\mu(d-B)/2+43/10^8\). These estimates at the tabulated ceilings are all negative. Lowering \(d\) decreases the clipped form pointwise.

## Reproduce

From this directory run:

    python3 -B certificate.py

The script authenticates the three pinned inputs by their SHA-256 digests. Directed integer intervals and exact rational comparisons verify the scalar bounds and all three margins.
