# How long can positive outgoing radiation reproduce the same clock channel?

At a fixed areal radius, an observer's clock speeds up relative to infinity as positive-energy radiation carries mass away. Varying the emission time between repetitions changes the clock phase even if each pulse carries exactly the same total energy. For the eight-level clock below, the seven complex coherences determine how much mass the source must spend in each time bin. One dimensionless example supports exactly **seven consecutive bins** with the target coherence $3/8$. An eighth bin exceeds the entire remaining mass budget.

## Clock and source

In $G=c=1$ units, take the exterior of a spherical emitter to be outgoing Vaidya with Bondi retarded time $u$ normalized at infinity. The line element is $ds^2=-(1-2m(u)/r)du^2-2\,du\,dr+r^2d\Omega^2$, and $T_{uu}=-m'(u)/(4\pi r^2)$. Positive outgoing luminosity means $-m'\ge0$. Support a test clock at fixed $r>2m(u)$ and outside the emitter. Its proper-time rate is $k=d\tau/du=\sqrt{1-2m/r}$. Hence $m=r(1-k^2)/2$ and the luminosity is $rkk'$. Assume separately that the source has $m\ge0$. Together these give a nondecreasing $0<k\le1$. [Vaidya's radiating-star solution](https://doi.org/10.1007/BF03173260) · [Outgoing-coordinate metric and stress tensor, Eqs. (2.3), (2.5) and (2.7)](https://arxiv.org/pdf/1408.4956)

In each bin of fixed length $H$ in $u$, every allowed emission history has the same initial and final Bondi mass. Its endpoint lapses are $k_i,k_f=k_i+\delta$. Fix the common phase reference in advance at $H(k_i+k_f)/2$ proper-time units for that bin. Let $\omega>0$ be the adjacent angular gap of the equally spaced eight-level clock. The phase $\phi=\omega[\int_0^H k\,du-H(k_i+k_f)/2]$ is common to all seven gaps. With one preparation-independent timing ensemble the eight normalized responses are $c_0=1$ and $c_j=\mathbb E e^{ij\phi}$ for $j=1,\ldots,7$. The target fixes each $c_j=s$ for $j>0$, including its phase. Allowing a different emission law, fitted phase origin, or selected sample for each gap changes the test. The sharp minimum possible symmetric phase radius $\alpha(s)$ follows by four-node quadrature with positive weights at paired angles. For $s=3/8$, $\alpha=2.743679921$ radians. [Seven-harmonic radius and attaining distribution](lapse-spread.md)

## Bounds from a single pulse

Calibrate an absolute-continuity and slope bound $0\le k'\le J$ almost everywhere, with $J>0$ in inverse units of $u$. For $0\le t\le H$ the endpoint and slope constraints imply
$$
\max(0,\delta-J(H-t))\ \le\ k(t)-k_i\ \le\ \min(\delta,Jt).
$$
The lower and upper limits correspond to the latest and earliest emission at slope $J$. For $0\le\delta\le JH$, integration gives the exact attainable phase interval $[-A,A]$, where
$$
A(\delta)=\frac{\omega\delta}{2}\left(H-\frac{\delta}{J}\right).
$$
Indeed, emit a single pulse lasting $\delta/J$, starting at $b\in[0,H-\delta/J]$. During emission, $-m'=rJ[k_i+J(t-b)]$. Outside it the luminosity is zero. Its integrated energy $r\delta(k_i+\delta/2)$ is independent of $b$. The phase is $\omega\delta[(H-\delta/J)/2-b]$, covering the interval continuously with a translated copy of the same luminosity profile. The sharp endpoints allow luminosity steps. With an additional smooth switching or bandwidth constraint these extremizers may only describe limiting profiles.

For $\alpha=\alpha(s)>0$, a bin requires $\alpha\le\omega JH^2/8$, and its lapse change must obey
$$
\delta_-\le\delta\le\delta_+,\qquad
\delta_\pm=\frac{JH}{2}\left(1\pm\sqrt{1-\frac{8\alpha}{\omega JH^2}}\right),
\qquad k_i+\delta\le1 .
$$
These conditions suffice within the exterior model. Choose each of the quadrature phases by translating the pulse and assign its quadrature weight. Above $\delta_+$, too much of the bin is already occupied by obligatory emission to produce the required spread. For $s=1$ a single history with zero excess phase suffices, including a stationary source with $\delta=0$. For $J=0$ only that stationary target is possible.

If bins share their mass endpoints in sequence and there is no replenishment, $\sum\delta_i\le1-k_0$. Thus for a feasible $s<1$ at fixed $H,J,\omega$,
$$
N_{\max}=\left\lfloor\frac{1-k_0}{\delta_-}\right\rfloor .
$$
Choose $\delta=\delta_-$ in each bin to attain the count. A required remnant $m_{\min}>0$ replaces 1 by $\sqrt{1-2m_{\min}/r}$. The bound uses each bin's marginal readout and also allows correlations between bins. Independent draws provide the stronger example of successive independent dephasing channels on the grid. Replenishment, a fresh source for each bin, or a different bin duration or gap changes the budget.

## Replaying the seven bins

Use a length unit $\ell$, with time unit $\ell/c$ and mass unit $c^2\ell/G$. Set $r=10,\ H=8,\ \omega=16,\ J=1/32,\ k_0=17/28$ in those units. The maximal one-bin radius is 4 radians. The two slope-limited endpoints are approximately $0.054946447$ and $0.195053553$ before applying the remaining mass condition. At the smaller root, the first bin radiates $0.348698987$ mass units. The seventh radiates $0.529845709$ and leaves $0.081981319$, giving $k_7=0.991767985$. Another minimal step would put $k_8>1$.

Run *python3 experiments/quantum-geometry/redshift-attribution/vaidya_budget.py*. The replay integrates luminosity for each of the eight timed pulses in every bin, reconstructs proper time from the evolving Bondi mass and checks the complex clock responses. It also enumerates all 495 placements of four active emission slots among twelve to check the earliest and latest phase bounds. For finite measurement errors one can use the existing tail witness. If the first six real harmonics each lie within $0.01$ of $3/8$ simultaneously, then $\Pr(|\phi|>\pi/2)>0.22282$. Even this weaker observation requires $A(\delta)>\pi/2$, hence $\delta>0.02758810$ and at most **14** bins at these settings. A data analysis must establish those simultaneous errors and the independent geometric calibration. [Tail witness](lapse-spread.md) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1196)

Measuring all seven real harmonics preserves the **seven-bin cap** even at finite precision. If there were eight bins, one would have $\delta\le(1-17/28)/8=11/224$. The phase bound is increasing up to this value, so $|\phi|\le495/196<\arccos(-5/6)$ in that bin. The degree-seven polynomial $Q(x)=(x+5/6)[(x-1)(x-1/2)(x+1/3)]^2$ is nonnegative at every such $x=\cos\phi$. Its Chebyshev coefficients in increasing order are $(-99,219,-227,204,-169,126,-81,27)/1728$. At the target, its mean is $-55/1536$. If the seven real responses in each bin are simultaneously within $\epsilon$ of $3/8$, their mean polynomial value is at most $-55/1536+(39/64)\epsilon$. Thus $\epsilon<55/936\simeq0.05876$ excludes eight bins. The script verifies the polynomial identity over the rationals and uses the degree-ten cosine lower bound at $495/196$. This is a sufficient error tolerance for the stated geometry and timing parameters.

The construction prescribes an exterior flux and a classical probability law over pulse times. A material emitter, its control energy, the fixed-radius support, propagation effects and nongravitational clock shifts require independent modeling or measurement. An event that controls the pulse must lie in the causal past of the relevant emission at the source. Each outgoing ray carries its retarded-time label to the test clock and then to infinity. A later readout can select a future pulse only after its signal reaches the emitter. Preselecting independent schedules realizes the example without such feedback. Conditioning on a readout of the same past pulse would define a different ensemble. The calculation gives clock statistics under specified weights and supplies neither a measured flux nor a gravitational derivation of Born probabilities.

When the incident Vaidya radiation crosses an outgoing shell, its retained energy can be compared to an independent arrival-time derivative. [Finite-duration transparent transfer](../interior-clock-mass/vaidya-shell-transfer.md)
