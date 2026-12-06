# The first frequency at which the RMS-force certificate fails

A force calibration can specify either the peak or the mean-square force. For an exactly closed single passive mode, the peak-force phase bound holds at every frequency. If an experiment instead inserts the root-mean-square (RMS) force of each drive into the same formula, the first interval of validity from zero ends at **$\omega T/(2\pi)=0.80522861\ldots$ natural periods**. The earlier low-frequency estimate proves at least three quarters of a period. [Peak-force proof and normalization](closed-force.md)

In unit time let $X_i''+\theta^2 X_i=y_i$ with zero displacement and velocity at both endpoints, $\theta=\omega T$, and set $B=\int y_A X_B$. The RMS certificate is $4\pi^2 |B|\le\|y_A\|_2\|y_B\|_2$. Polarizing the self-pair estimate gives the two-drive bound because integration by parts makes the form symmetric on the linear space of closed responses. Put $r=(\theta/\pi)^2$. For sine coefficients $c_n$ of a clamped displacement the velocity constraints say that $\sum n c_n=0$ separately for odd and even $n$. Parseval gives both required signed forms as
$$
\sum_n (n^2-r)(n^2-r\pm4)c_n^2\ge0 .
$$
The displacement is in $H^2$, so the velocity sums converge absolutely. The existing argument covers $0\le r\le9/4$. We now follow all four forms on $9/4\le r\le3$.

## Where positivity is lost

For even harmonics the plus form is positive. For odd harmonics the minus form is nonnegative term by term. For the even minus form only $n=2$ has negative weight, of magnitude at most 4. For even $n\ge4$, its tail weight is at least $(13/16)(9/16)n^4$. The closure equation and weighted Cauchy–Schwarz absorb the negative head since $4\,(256/117)\sum_{n=4,6,\ldots}n^{-2}<4$. Even the elementary estimate $\sum_{n=4,6,\ldots}n^{-2}\le1/4$ suffices.

In the odd plus form put $b_n=(n^2-r)(n^2-r+4)$. Only $b_1$ is negative. Eliminating $c_1$ makes positivity equivalent to
$$
 S(r)=\frac1{b_1}+\sum_{n=3,5,\ldots}\frac{n^2}{b_n}\le0.
$$
Indeed Cauchy–Schwarz gives $(\sum_{n\ge3} n c_n)^2\le(\sum n^2/b_n)(\sum b_n c_n^2)$ on the odd tail. If $S>0$, some finite odd tail up to $L$ already satisfies $t_L=\sum_{3\le n\le L} n^2/b_n>-1/b_1$. Taking $c_n=n/b_n$ there and $c_1=-t_L$ gives signed form $t_L(1+b_1t_L)<0$. Both velocities vanish exactly. At $S=0$ the infinite response $c_n=n/b_n$ on all odd harmonics saturates the bound. Its $O(n^{-3})$ decay puts the displacement in $H^2$.

Each summand in $S$ is increasing on $[9/4,3]$. Its derivative has the sign of $2(n^2+2-r)$ and only the head derivative vanishes at the right endpoint. The series converges uniformly because its tail is $O(1/n^2)$ uniformly on this interval. The endpoint signs and continuity therefore give a unique first root $r_*$. Logarithmically differentiating the cosine product and using partial fractions gives an alternative expression here, with $u=\sqrt r$ and $v=\sqrt{4-r}$,
$$
 S(r)=\frac{\pi}{16}\,[u\tan(\pi u/2)+v\tanh(\pi v/2)].
$$
[NIST cosine product, Eq. 4.22.2](https://dlmf.nist.gov/4.22.E2)

## Certified interval and a force pulse that violates the RMS estimate

The replay brackets the root by **$2.5935724<r_*<2.5935725$** using rational arithmetic. For odd $n\ge5$,
$$
\left|\frac{n^2}{b_n}-\frac1{n^2-1}\right|
=\frac{|(2r-5)n^2+r(4-r)|}{b_n(n^2-1)}\le\frac{2}{n^4}.
$$
The comparison tail past odd $L$ sums to $1/[2(L+1)]$ by telescoping, and its error is bounded by $1/(3L^3)$ by integration over steps of length two. The replay checks opposite signs using $L=1023$. At $r=11/4$ it builds the finite odd response through $n=95$ and obtains $4\pi^2 B/\|y\|_2^2=1.019911233805$ for two identical drives. An independent time-grid calculation integrates the force times displacement and the squared force. Scaling the finite smooth drive to a prescribed peak preserves this RMS ratio. The all-frequency bound in terms of the peak force still applies. This is a prediction for a linear lossless model.

Run `python3 experiments/quantum-geometry/interior-clock-mass/rms_window.py`. The current [Lean research statement](https://github.com/the-omega-institute/trureturing/pull/40654) reaches $r=9/4$ in coefficient space. The sharp first cutoff, its equality response and the connection to physical RMS force have a written proof. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1058)
