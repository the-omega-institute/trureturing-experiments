# Exact longitudinal spectral exponents at degrees four and five

The variational exponents for the full degree-four and degree-five longitudinal Fourier Hamiltonians saturate the shifted-grid upper bound. They have values \(\beta_4=3/5\) and \(\beta_5=2/3\), respectively. Their classical phase volumes and reciprocal quantum eigenvalue counts have logarithmic energy exponents \(24/5\) and \(20/3\).

## Sign-concentrated momentum profiles

Use the real mean-zero trigonometric space of degree at most \(m\) on the circle. The variational constraints for the logarithmic growth exponent are

\[
 \max Q\le1,\qquad \beta-\min Q\le1,\qquad
 p(x)>0\ \Longrightarrow\ Q(x)\ge\beta .
\]

The shifted-grid bound is \(\beta_m\le(m-1)/(m+1)\). [Variational characterization](https://github.com/the-omega-institute/trureturing-experiments/blob/f1ff835cb16dbf7318a3ac2615f82e94e1daa21d/experiments/quantum-geometry/radiation-two-harmonic-polynomial-spectrum/README.md) · [Shifted-grid bound](https://github.com/the-omega-institute/trureturing-experiments/blob/c17ce464b9ebc00e0f762432ea7b4646717b5019/experiments/quantum-geometry/radiation-degree-two-growth-exponent/README.md).

For each \(m\ge2\), put \(\theta=\pi/(m+1)\), \(a=\cos\theta\), and define

\[
 c_j=\sin((j+1)\theta),\quad
 p_0(x)=(\cos x-a)\left|\sum_{j=0}^{m-1}c_j e^{ijx}\right|^2 .
\]

The degree is at most \(m\). The recurrence \(c_{j-1}+c_{j+1}=2ac_j\) with zero endpoint coefficients yields \(\sum_{j=0}^{m-2}c_jc_{j+1}=a\sum_{j=0}^{m-1}c_j^2\). Orthogonality of the Fourier characters gives zero mean for \(p_0\). It is positive at zero and can be positively normalized to unit \(L^2\) norm. Its positive set is contained in \(\cos x>a\).

We construct nonnegative polynomials \(f\) of degree at most \(m\), having mean \(2/(m+1)\), bounded above by \(1+2/(m+1)\), and satisfying \(f\ge1\) on \(\cos x\ge a\). Then \(Q=f-2/(m+1)\) and the momentum above are feasible for \(\beta=1-2/(m+1)\).

## Degree four

Write \(z=\cos x\), \(a=(1+\sqrt5)/4\), \(c=(\sqrt5-1)/4\). Our function is

\[
 f_4(x)=\frac{(z+1)(z+c)^2(2-z)}
                   {(a+1)(a+c)^2(2-a)}.
\]

It is nonnegative and is an even trigonometric polynomial of degree four. The five-point grid shifted by \(\pi/5\) has cosine values \(a,-c,-1,-c,a\). Thus the samples of \(f_4\) sum to two. Since its degree is strictly less than five, exact quadrature gives its mean \(2/5\).

To verify the remaining bounds, write \(N(z)=(2+z-z^2)(z+c)^2\). Its derivative is

\[
 N'(z)=(z+c)[4+c+(3-2c)z-4z^2].
\]

The bracket is concave and positive at \(z=-c\) and \(z=1\), so \(N\) is increasing on \([-c,1]\). In particular \(f_4\ge1\) on \([a,1]\). On \([-1,-c]\),

\[
 N(z)\le\tfrac94(1-c)^2<2(1+c)^2=N(1).
\]

The strict inequality follows from \(c>1/4\). For the maximum ratio one has

\[
 \frac{N(1)}{N(a)}=
 \frac{2(1+c)^2}{(a+1)(5/4)(2-a)}<\frac75.
\]

For instance \(4/5<a<5/6\) and \(3/10<c<1/3\) follow by squaring the corresponding positive bounds on \(\sqrt5\). These imply \(N(1)<32/9\) and \(N(a)>(9/5)(5/4)(7/6)=21/8\). Their ratio is less than \(256/189<7/5\).

The constructed configuration gives \(\beta_4\ge3/5\). The general shifted-grid bound gives equality.

## Degree five

Put \(a=\sqrt3/2\). Use

\[
 f_5(x)=\frac{z^2(z+a)^2(3/2-z)}
                  {a^2(2a)^2(3/2-a)}.
\]

The six-point grid shifted by \(\pi/6\) has cosine values \(a,0,-a,-a,0,a\), so the mean is \(1/3\). The function is nonnegative and has degree five. Let \(N(z)\) denote its numerator. On \(0<z\le1\) its logarithmic derivative is

\[
  \frac{2}{z}+\frac{2}{z+a}-\frac1{3/2-z}>0
\]

because the first and third terms have nonnegative sum. Hence \(f_5\ge1\) on \([a,1]\) and the maximum on \([0,1]\) occurs at one. On \([-1,0]\), the elementary quadratic bound gives \(|z(z+a)|\le\max(a^2/4,1-a)=3/16\). Thus \(N(z)\le(5/2)(3/16)^2<N(1)\).

Finally,

\[
 \frac{N(1)}{N(a)}
       =\frac{1/2\,(1+a)^2}{(9/4)(3/2-a)}<\frac43 .
\]

Indeed \(a<7/8\) gives the upper bound \((1/2)(15/8)^2/[(9/4)(5/8)]=5/4\). This proves \(\beta_5=2/3\).

## Consequence for finite-mode quantum counting

At fixed positive \(\hbar\), fixed prescribed means and fixed Gaussian coherent metric, the established variational growth theorem gives

\[
 \lim_{E\to\infty}\frac{\log n_K(E)}{\log E}
 =
 \lim_{E\to\infty}\frac{\log\operatorname{vol}_{4m}\{H\le E\}}{\log E}
 =
 \begin{cases}
 24/5,&m=4,\\
 20/3,&m=5.
 \end{cases}
\]

These are exact logarithmic exponents for the reduced smooth material-area Hamiltonian. The degree-asymptotic deficit and the exact values in higher degrees are separate variational questions.

## Replay

The companion checks two immutable arguments, the sine recurrence, exact rational bounds on the radicals, and finite grid and profile evaluations.

~~~sh
python3 -B ch39-radiation-degree-four-five-exponents.py
~~~
