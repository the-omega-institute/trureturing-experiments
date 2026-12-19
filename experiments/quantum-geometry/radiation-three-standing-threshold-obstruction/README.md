# An earlier mixed-mode quartic transition for three standing radiation modes

Retain the three inversion-even planar standing modes of wave numbers \(1,2,3\) in the actual radiation trace graph. An exact positive mixed direction occurs strictly before the predicted pure third-mode threshold. A separate small-parameter sign bound establishes a nonempty initial interval of negative definiteness.

## Physical normalization and exact recurrence

Use the reference radiation slice and normalized planar shape and momentum of the two-standing calculation, with
\[
 X=t^2,\quad
 u=\sum_{n=1}^3 A_n\cos(nx),\qquad
 w=\sum_{n=1}^3 W_n\cos(nx),\qquad
 p=\widehat p=\sum_{n=1}^3(W_n+n^2 XA_n/2)\cos(nx).
\]
The logarithmic shape is \(u\,\mathrm{diag}(2,-1,-1)\) and the trace-free canonical momentum is \(\Pi_* p\,\mathrm{diag}(2,-1,-1)/6\), with \(\Pi_*=M^2 Vh\), \(V=a^3,\ a=a_{\rm rad}t,\ h=(a_{\rm rad}t^2)^{-1}\). All fields depend on one spatial coordinate and are inversion-even. The gravitational momentum density is longitudinal and has zero mean, so the vector-momentum solve on the planar local relabeling slice gives zero.

The conformal Hamiltonian is \(-2ah\int T\), with degree-four term \(M^2a_{\rm rad}^2{\cal V}F_4\), \({\cal V}=(2\pi)^3\), and \(\Theta=T/\Pi_*\). The prefactor is positive. Each pair \((A_n,W_n)\) is related bijectively to the physical real oscillator quadratures by
\[
 A_n=\alpha\sqrt{\omega_n}(\xi_n-2b_nq_n),\quad
 W_n=-3\alpha\sqrt{\omega_n}(\xi_n-b_nq_n),\quad
 \omega_n=n/\sqrt3,\quad b_n=(\omega_n t)^{-1},\quad
 \alpha=(3M a_{\rm rad}/\sqrt3)^{-1}\sqrt{2/{\cal V}}.
\]
Thus the result concerns the actual principal quartic in physical canonical coordinates. The linear chart connection is quadratic. [Two-standing coefficient and normalization source](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Planar trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131)

As in the two-standing trace calculation, let \(d\) multiply signed Fourier coefficients by their integer frequency, so ordinary differentiation is \(id\). Set
\[
 \Theta_1=-X d^2u/2,\quad C_1=-2dw/3,\quad
 C_2=p\,du-\tfrac23d\Theta_2,\quad C_3=-\tfrac23d\Theta_3 .
\]
The actual momentum row at positive amplitude orders is \(i\sqrt X C_j\). The scalar trace recurrence is
\[
\begin{split}
 R_2&=X(4u d^2u+\tfrac72(du)^2),\\
 R_3&=X(-4u^2d^2u-7u(du)^2),\\
 R_4&=X(\tfrac83u^3d^2u+7u^2(du)^2),\\
 B_2&=(p^2-\Theta_1^2)/3-R_2/2-X C_1^2/8,\\
 B_3&=-2\Theta_1\Theta_2/3-R_3/2-X(2C_1C_2-2u C_1^2)/8,\\
 B_4&=-(2\Theta_1\Theta_3+\Theta_2^2)/3-R_4/2\\
 &\quad-X(2C_1C_3+C_2^2-4u C_1C_2+2u^2 C_1^2)/8-X^2 C_1^4/768 .
\end{split}
\]
Here \(\Theta_j=-B_j/2\) and \(F_j=\langle B_j\rangle\) by the regular trace graph. All intermediate signed Fourier frequencies are retained through the fourth order. The recurrence includes the resonances \(1+1+1=3\) and \(1+3=2+2\). Since \(p^2-\Theta_1^2=w^2-2w\Theta_1\), \(F_4\) has coefficient degree at most three in \(X\). The exact replay interpolates at \(X=0,1,2,3\) and checks \(X=4\). It finds 14 nonzero cubic amplitude monomials and 62 quartic monomials. Translation by \(\pi\) reverses both odd modes together and fixes mode two, giving the corresponding quartic parity.

## Exact mixed witness and pure-sign margin

For
\[
 z=(A_1,W_1,A_2,W_2,A_3,W_3)=(12,1,0,0,-1,7)
\]
the exact quartic is
\[
 F_4(X,z)=-\frac{3911}{432}+\frac{3046783}{2592}X
        -\frac{16458653}{41472}X^2+\frac{176674259}{46656}X^3 .
\]
In particular,
\[
 \boxed{F_4(1/125,z)=\frac{238346659447}{729000000000}>0.}
\]
One can multiply all six amplitudes by any arbitrarily small common factor in the regular trace chart and retain this sign.

On every pure mode \(n\), the quartic restricts to the pinned binary quartic \(f_{n^2X}(A_n,W_n)\), as follows by scaling each signed derivative by \(n\). The replay checks all three coefficient tables. The pinned Sturm certificate proves strict negative definiteness for \(0<Y<\zeta\), with \(\zeta\in(0.109821495,0.109821498)\). At \(X=1/125\), all pure parameters are bounded by \(9/125=0.072<\zeta\), with a margin greater than \(0.0378\). The full quartic is therefore indefinite already at \(X=1/125\). The pure third-mode threshold would instead be \(\zeta/9>0.0122023883\). [Single-standing sign and discriminant certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md)

## Initial negative-definite interval

Put \(s=X^{1/4}\), \(A_i=a_i/s\), and \(W_i=w_i\). All nonzero monomials satisfy \(4j\ge m_1+m_3+m_5\) when their parameter exponent is \(j\) and their amplitude exponents are \(m_1,\ldots,m_6\). Thus the scaled quartic is polynomial at \(s=0\). Its negative constant term is \(G_a+G_w\), where
\[
 \begin{split}
 G_a={}&a_1^4/16+a_2^4/4+9a_3^4/16
      +5a_1^2a_2^2/8+5a_1^2a_3^2/4+13a_2^2a_3^2/8\\
 &\quad+9a_1a_2^2a_3/8+a_1^3a_3/4,\\
 G_w={}&\sum_i w_i^4/288+\sum_{i<j}w_i^2w_j^2/72
             +w_1^3w_3/216+w_1w_2^2w_3/72 .
 \end{split}
\]
The signed terms obey
\[
 |a_1^3a_3|/4\le a_1^4/32+a_1^2a_3^2/2,\quad
 9|a_1a_2^2a_3|/8\le9(a_1^2a_2^2+a_2^2a_3^2)/16,
\]
\[
 |w_1^3w_3|/216\le w_1^4/576+w_1^2w_3^2/324,\quad
 |w_1w_2^2w_3|/72\le(w_1^2w_2^2+w_2^2w_3^2)/144 .
\]
After these absorptions every pair-square coefficient is nonnegative and every fourth-power coefficient is at least \(1/576\). Hence \(G_a+G_w\ge \sum_i(a_i^4+w_i^4)/576\). By homogeneity normalize the largest absolute scaled coordinate to one. Each monomial has absolute value at most one. Sum the absolute coefficients of the nonconstant scaled terms multiplied by \(s^k\) at \(s=1/100\). The exact margin between \(1/576\) and this sum is
\[
 \frac{2094141554308736007763579}{2592000000000000000000000000}>0.
\]
Positive powers are nondecreasing on this interval, so strict negative definiteness holds for \(0<s\le1/100\), i.e. \(0<X\le10^{-8}\).

The spherical maximum is continuous at every positive parameter. Thus the first loss of negative ellipticity satisfies
\[
              10^{-8}<X_c^{(1,2,3)}<1/125 .
\]
All pure modes are negative there, and every first-transition zero direction is mixed. The exact threshold value, number of projective critical zeros, transverse Hessians and sign of physical energy drift there remain to be established.

## Replay

The standard-library script reuses the pinned exact signed Fourier representation and interpolation. It checks the entire \((1,2)\) restriction at five parameter values, the three pure coefficient tables, and 30 physical trace-jet fixture comparisons via the independently implemented exact trace recurrence. It replays the single-standing Sturm certificate, verifies the scaled constant terms and absolute remainder bound, and checks the rational mixed witness.

The pinned scripts can be supplied by the named arguments --two, --jet, and --single when the files are outside their sibling experiment directories. All checks passed.
