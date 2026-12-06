# How often must a scalar clock phase jump?

A balanced clock with eight equally spaced levels has seven nonzero positive energy gaps. Suppose a common fluctuating phase produces the same factor $c_k(t)=e^{-\lambda t}$ at each gap $k=1,\ldots,7$ for every elapsed time, with $\lambda>0$. Remove a known deterministic phase in the external reference. Consider stationary independent phase increments consisting of Brownian diffusion with variance $2Dt$ and a finite compound Poisson jump measure $\nu$ of total rate $L$. Then
$$
-\frac1t\log|c_k(t)|=Dk^2+\int(1-\cos k\theta)\,d\nu(\theta).
$$
Here $\theta$ is in radians and $D,L,\lambda$ use the same inverse-time unit for dimensionless phase. Symmetrization preserves these rates and realizes real positive coherences. A one-time phase distribution alone supplies no event rate. [Brownian and compound Poisson characteristic exponent](https://www.math.utah.edu/~davar/math7880/S11/Chapters/Ch7.pdf) · [Single-window experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/1152)

## Lower bound and six jump phases attaining it

The real Toeplitz matrix of the eight cosine moments of the nonnegative jump measure must be positive semidefinite. Its entries are the integral of $\cos((i-j)\theta)$ for $0\le i,j\le7$, so
$$
M=\lambda I+(L-\lambda)\mathbf1\mathbf1^\top+D[(i-j)^2]_{ij}.
$$
Set $x_i=i-7/2$ and $y_i=x_i^2-21/4$. Both have zero sum, and their squared norms are $42$ and $168$. The quadratic form on $x$ yields $D\le\lambda/84$. In the orthonormal directions $\mathbf1/\sqrt8$ and $y/\sqrt{168}$ the diagonal entries are $8L-7\lambda+84D$ and $\lambda$, with off-diagonal $\sqrt{8\cdot168}D$. Its determinant gives
$$
L\ge 7\lambda/8-10.5D+168D^2/\lambda .
$$
The right side decreases throughout the allowed interval, giving **$L\ge65\lambda/84$** at $D=\lambda/84$. Positivity of finite Toeplitz moments is the basis of the classical trigonometric moment construction. [Vandermonde decomposition of Toeplitz matrices](https://doi.org/10.1016/j.sigpro.2017.07.024)

For a direct attaining law, set $\lambda=1$ temporarily. At equality the null vector $x$ forces $\sum_{j=0}^7 x_j e^{\mathrm{i}j\theta}=0$ on the support. Factoring out the root at $e^{i\theta}=1$ gives the reciprocal polynomial with coefficients $(7,12,15,16,15,12,7)$. Writing $u=2\cos\theta$ reduces it to $7u^3+12u^2-6u-8=0$. Use the six phases $\pm\arccos(u_j/2)$ from its three roots. Choose combined weights $w_j$ on each symmetric pair to give moments of $1,u,u^2$ equal to $65/84,-36/84,100/84$ respectively. The unique weights are
$$
w_j=\frac{455u_j^2+528u_j-122}{84(21u_j^2+24u_j-6)} .
$$
The roots are respectively in $(0.85,0.86)$, $(-0.73,-0.72)$ and $(-1.85,-1.84)$, verified by endpoint signs. Numerator and denominator have the same sign in each interval. The table restores the general scale.

| Absolute jump phase (radians) | Combined rate divided by $\lambda$ |
|---:|---:|
| 1.129394706795 | 0.263855808665 |
| 1.942181427232 | 0.255823222809 |
| 2.742576226493 | 0.254130492335 |

Each sign receives half the pair rate. The replay reduces $\cos(k\theta)=T_k(u/2)$ modulo the cubic using exact rationals and obtains $Dk^2+L-\sum_j w_j\cos(k\theta_j)=1$ at all seven gaps. It also reconstructs the weights by numerical interpolation and propagates the characteristic functions at three elapsed times.

## Nondecreasing time and finite sampling

A real nondecreasing clock with stationary independent increments has no Brownian part. At $D=0$ the lower bound is **$7\lambda/8$**. Seven jumps with phases $2\pi j/8$, $j=1,\ldots,7$, each at rate $\lambda/8$, attain it by the root-of-unity sum. These positive representatives lift to nonnegative real time increments. An external deterministic advance can give strict increase between events, with its known phase removed in the readout. The lifted clock has jumps.

There is a stronger obstruction to an *exact all-window* exponential law for continuous scalar proper times. Let a single preparation law govern continuous unwrapped phase paths on $[0,T]$ with integrable total variation $V$. Along partitions with mesh tending to zero, continuity gives $\max|\Delta\theta|\to0$. Consequently $\sum(1-\cos\Delta\theta)\le V\max|\Delta\theta|/2\to0$ pathwise. Also $1-\cos u\le |u|$, so $V$ dominates the sum in expectation. If every interval of length $\Delta t$ had real coherence $e^{-\lambda\Delta t}$, that same expected sum would tend to $\lambda T>0$. Correlated paths still obey this argument. Continuous monotone proper time with finite expected elapsed time has finite expected total variation, as does its phase after subtracting a deterministic smooth reference.

A fixed time grid admits a continuous scalar counterexample. On each interval of duration $h$, independently sample a bounded signed phase from the single-window eight-atom law with the seven moments $s=e^{-\lambda h}$. Interpolate proper time with constant rate $k_0+\theta/(\omega h)$ in the interval, where $\omega$ is the fundamental angular gap and $k_0$ the calibrated reference rate. When the largest $|\theta|/(\omega h)$ fits inside both permitted rate margins, the paths are continuous, nondecreasing and bounded in rate. The grid increments reproduce the target product of channels after reference correction. Subintervals of a grid cell probe different moments. This scalar construction specifies no source, stress tensor or solution of the gravitational field equations. Distinguishing these models requires a calibrated external reference and information about shorter intervals. No time-resolved clock data enter this calculation.

Run `python3 experiments/quantum-geometry/redshift-attribution/lapse_jump_rate.py`. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1160)
