# An upper bound on delay from a shifted reflection of pure radiation covariances

Consider the exact late radiation model with \(a(t)=At\), start time \(\eta_0>0\), and \(\gamma=\mathfrak h/360\). Refer two radial covariances to the slice \(\tau=t+M=0\), with \(M\ge0\). Suppose their diagonal entries \(A(k),B(k)\) agree and their cross entries are \(U_\pm(k)=\pm z(k)\). Use the infrared and ultraviolet moment assumptions of the finite-horizon reconstruction. Assume both states are pure, with \(A B-z^2=(\mathfrak h k)^2\), and both have the same exact late profile \(J(t)=Dt-\gamma/t^2\) for \(t\ge\eta_0\). Then \(M/\eta_0<289000\). If the states are distinct and the observations with source onset \(s_*>\eta_0\) agree through \(T>s_*\), then \(T<2s_*+289000\eta_0\). The bound is specific to covariances with this shifted reflection symmetry. [Pure covariance construction and rigidity](https://github.com/the-omega-institute/trureturing-experiments/blob/a434dfeddfe098501553fa0138d287d04d0fd595/experiments/quantum-geometry/radiation-pure-covariance-delay/README.md)

## A dual bound for the averaged Wick profile

Write \(A_0(k)=\mathfrak h k\), \(p=(B-A)/2\), and \(S=(A+B)/2=\sqrt{A_0^2+p^2+z^2}\). Let \(\theta\) be a real compactly supported integrable function in \(\tau\ge M+\eta_0\) with mass one, and put \(q(k)=\int\theta(\tau)\cos(2k\tau)\,d\tau\). The sign of \(\theta\) may vary. Assume \(|q|\le1\). If \(J_{\rm av}(\tau)\) is the average of the two Wick profiles in the shifted coordinate, opposite sine terms cancel and
\[
 \int\theta J_{\rm av}
 =\int_0^\infty [S-A_0-pq]\,dk
 \ \ge\ -\mathfrak h\int_0^\infty kq^2\,dk .
\]
The inequality uses \(\sqrt{A_0^2+p^2+z^2}\ge A_0\sqrt{1-q^2}+pq\) by Cauchy–Schwarz and \(1-\sqrt{1-q^2}\le q^2\). Near zero the integrand groups as \((A-A_0)+p(1-q)\) with \(1-q=O(k^2)\). The vacuum-subtracted position entry and \(k^2p\) are locally integrable by the position and energy conditions at the shifted slice. The same grouping with \(1-\cos(2k\tau)\) supplies a bound uniform over the compact support of \(\theta\), justifying the integral exchange. The ultraviolet part is absolutely integrable by the spectral moment assumptions.

The profile of each state is bounded below in time. At low frequency positivity bounds the vacuum-subtracted variance below by \(-A_0\). At high frequency the integrable covariance departures from vacuum bound it below uniformly. As a result \(D\ge0\). Thus, if the mean \(\int\tau\theta(\tau)\,d\tau\le M\), the exact late profile and the dual bound give
\[
 \gamma\int\frac{\theta(\tau)}{(\tau-M)^2}\,d\tau
 \ \le\ \mathfrak h\int_0^\infty kq(k)^2\,dk . \tag{1}
\]
The mean constraint calls for a signed test because the entire support is to the right of \(M\). [Free Wick profile and the nonnegative late slope](https://github.com/the-omega-institute/trureturing-experiments/blob/3cae939a682cb69bae5ca20234f795bb7d81cd16/experiments/quantum-geometry/radiation-wick-square-stability/README.md)

## A signed test with a bounded cosine transform

Suppose \(M\ge16\eta_0\). Use the triangular density \(\rho_d(\tau)=(1-|\tau|/d)_+/d\), whose Fourier multiplier at frequency \(2k\) is \(\operatorname{sinc}^2(kd)\). Put \(d=M/16\), \(L=9M/8\), and
\[
 \theta_b=\rho_d*\left(\frac98\delta_L-\frac18\delta_{3L}\right).
\]
Its mass is one, its mean is \(3L/4=27M/32\), and its support begins at \(L-d=17M/16\). With \(u=\cos(2kL)\), its cosine transform is \(\operatorname{sinc}^2(kd)(3u-u^3)/2\). The cubic is increasing on \([-1,1]\), takes endpoint values \(\pm1\), and therefore bounds the transform in absolute value by one. For the energy bound use \(|\operatorname{sinc}(kd)|\le\min(1,(kd)^{-1})\) and split the integral at \(1/d\). This gives \(\int_0^\infty kq_b^2\,dk\le d^{-2}=256/M^2\). The negative component of \(\theta_b\) lies at distance at least \(M\) from \(\tau=M\). The anomaly integral of \(\theta_b\) is therefore at least \(-1/(8M^2)\).

Use also \(\theta_e(\tau)=\rho_{\eta_0/2}(\tau-M-2\eta_0)\). Its cosine transform has absolute value at most one and energy at most \(4/\eta_0^2\) by the same calculation. Its support lies at distances between \(3\eta_0/2\) and \(5\eta_0/2\) to the right of \(M\), so the anomaly integral is at least \(4/(25\eta_0^2)\). For \(0<\epsilon\le1/32\) the mixture \(\theta=(1-\epsilon)\theta_b+\epsilon\theta_e\) has mass one and mean at most \(M\), because \(2\epsilon\eta_0\le (1-\epsilon)5M/32\). The support is late and \(|q|\le1\). Equation (1) now implies
\[
 \gamma\left[\frac{4\epsilon}{25\eta_0^2}-\frac{1}{8M^2}\right]
 \le \mathfrak h\left[\frac{512}{M^2}+\frac{8\epsilon^2}{\eta_0^2}\right].
\]
Take \(g=\gamma/\mathfrak h=1/360\) and \(\epsilon=g/100=1/36000\). The coefficient \(4g\epsilon/25-8\epsilon^2=1/162000000\) is positive. Consequently
\[
 (M/\eta_0)^2\le162000000(512+g/8)<289000^2 .
\]
The same bound holds when \(M<16\eta_0\).

The common energy spectrum fixes the lag contribution to the covariance reconstruction. Equality through \(T\) then forces the Wick difference to vanish on \([2s_*-T,T]\). The common late profile gives vanishing on \([\eta_0,\infty)\), so together they cover \([2s_*-T,\infty)\). The difference is odd about \(t=-M\). If \(2s_*-T\le -M\), oddness gives zero on the entire line. The derivative of the odd Wick difference is the cosine transform of \(4kz(k)\) in the shifted coordinate. The moment conditions make \(kz\) integrable, so cosine uniqueness gives \(z=0\) almost everywhere in the radial density class. If the states are distinct, it follows that \(T<2s_*+M\). This completes the deadline bound. [Finite-horizon reconstruction and the sum window](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

## Replay

Run `python3 -B ch39-radiation-pure-reflection-obstruction.py` beside this README. Supply the pinned pure covariance, Wick stability and covariance reconstruction README paths in that order if the neighboring files have changed. The replay checks the signed test coefficients, support, mean, energy and rational deadline bound.
