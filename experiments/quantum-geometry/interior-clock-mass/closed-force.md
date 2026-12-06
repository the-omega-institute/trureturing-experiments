# The largest closed two-clock phase in a fixed time

Softening a shell's radial spring increases its static displacement. A clock experiment also has a finite duration and must recombine the radial alternatives before the final readout. For a passive harmonic mediator these requirements give a sharp limit, uniform in every normal frequency.

Let the mass matrix $M$ be real positive definite and the time-independent stiffness $K$ be real positive semidefinite. Each clock has a fixed physical force difference $F_i$ between its two levels, switched by a real measurable function $|y_i(t)|\le1$. Define $f_i=M^{-1/2}F_i$. Assume the conditional position and velocity differences of each drive vanish at both ends of the interval. Then the magnitude of the unwrapped conditional phase obeys
$$
 |\phi_{11}-\phi_{10}-\phi_{01}+\phi_{00}|
 \le \frac{T^3}{4\pi^2\hbar}\,\|f_A\|\,\|f_B\|.
$$
Aligned constant forces on a single mode of period T attain equality. Direct clock–clock terms, active or time-varying stiffness, nonlinear shell motion and incomplete closure require separate treatment. The driven-oscillator phase and the phase-space closure condition are standard in state-dependent force gates. This calculation optimizes over both the bounded force waveforms and the passive frequencies. [State-dependent force gates](https://doi.org/10.1103/PhysRevA.71.062309) · [Two-clock shell readout](two-clock-phase.md)

## Reduction to one mode

Diagonalize $M^{-1/2}KM^{-1/2}$. Write $\theta=\omega T$ for one normal mode and set $s=t/T$. For a unit scalar drive b on $[0,1]$ let $X_b''+\theta^2X_b=b$, with zero initial data. Its Green kernel is $\sin(\theta s)/\theta$, with value s at zero frequency. In a mode coupled to both clocks, both conditional motions close. The dimensionless bilinear phase is
$$
 B_\theta(a,b)=\tfrac12\int_0^1[a(s)X_b(s)+b(s)X_a(s)]\,ds=\int_0^1 a X_b .
$$
Integration by parts and the endpoint conditions give the equality. In the original units the mode contributes $T^3 f_{A,j} f_{B,j} B_\theta/\hbar$ up to the convention for the evolution phase. Summing absolute values and applying Cauchy–Schwarz to the normal-mode force components suffices once $|B_\theta|\le1/(4\pi^2)$ is established. A mode coupled to only one clock contributes zero to the conditional phase.

## Low frequencies, including a free mode

For $0\le\theta\le3\pi/2$ we prove the stronger quadratic inequality
$$
 4\pi^2\left|\int_0^1 X(X''+\theta^2X)\right|
 \le \int_0^1 |X''+\theta^2X|^2
$$
for any real trajectory with $X=X'=0$ at both ends. It implies the bound for two different closed drives by polarization of the symmetric form on their linear span, using the input $L^2$ norm and $\|a\|_2,\|b\|_2\le1$.

Write $X=\sum_{n\ge1}c_n\sin(n\pi s)$ and $r=(\theta/\pi)^2\le9/4$. The two velocity conditions give $\sum_{n\text{ odd}}n c_n=\sum_{n\text{ even}}n c_n=0$. These traces are legitimate because $X\in H^2$, and Cauchy–Schwarz gives $\sum n|c_n|<\infty$. By Parseval it suffices to show $\sum_n b_n^\pm c_n^2\ge0$ for both signs, where $b_n^\pm=(n^2-r)(n^2-r\pm4)$. In either parity sector, if only index i is negative, weighted Cauchy–Schwarz on $i c_i=-\sum_{n>i}n c_n$ suffices when
$$
 (-b_i)\sum_{n>i\ \mathrm{in\ sector}}\frac{n^2}{b_n}\le i^2 .
$$

* For the plus sign, only $i=1$ can be negative, when $r>1$. Then $-b_1\le55/16$. For odd $n\ge3$, $b_n/n^4\ge (1-9/(4n^2))(1+7/(4n^2))\ge 43/48$. Hence the left side is at most $(55/16)(48/43)(\pi^2/8-1)<1$.
* For the minus sign in the even sector, $i=2$ can be negative. Here $-b_2\le4$ and for even $n\ge4$, $b_n/n^4\ge(1-9/64)(1-25/64)>1/2$. Thus the left side is at most $8(\pi^2/24-1/4)<4$.
* For the minus sign in the odd sector, $i=1$ can be negative only for $0\le r<1$. Each term $(1-r)(3+r)n^2/[(n^2-r)(n^2-r-4)]$ for odd $n\ge3$ is decreasing in r. Its logarithmic derivative is at most $-2/3+1/8+1/4<0$. At $r=0$ the sum is $3\sum_{n=3,5,\ldots}1/(n^2-4)=1$ by telescoping. Zero coefficients need no compensation.

For experiments calibrated by root-mean-square force, the [sharp first frequency threshold](rms-window.md) extends this estimate up to approximately 0.80523 natural periods and gives a smooth closed pulse that violates it above the threshold.

## Between three quarters and one period

Write $x=\theta/(2\pi)\in[3/4,1]$. Extend each drive by zero to the end of one natural period, and renormalize this longer period to unit length. The common support has length x. Position and velocity close at the edge of the support, so the extended trajectory solves the same forced equation throughout the period. Each drive w has zero first harmonic. Define its mean m and Fourier coefficients $w_n$ in the unit-period coordinate. The normalized full-period quadratic form, after multiplying by $4\pi^2$, is
$$
 P(w)=m^2-\sum_{|n|\ge2}\frac{|w_n|^2}{n^2-1}.
$$
Indeed the periodic response in mode n has multiplier $1/[4\pi^2(1-n^2)]$, and any homogeneous first harmonic is orthogonal to the drive. Time rescaling multiplies the physical bilinear phase by the cube of the duration. For the extended controls it is therefore enough to bound the polarized expression by $x^3$.

Put $u=(a+b)/2$ and $v=(a-b)/2$, so $|u|+|v|\le1$. Then $P(u)-P(v)\le m_u^2+\|v\|_2^2/3\le m_u^2+(x-|m_u|)/3$. Interchanging u and v treats the opposite sign. Center the supported interval at the origin. Its cosine integral at frequency one is $\sin(\pi x)/\pi$. Since u has zero first harmonic, integrating $(1-\operatorname{sgn}(m_u)u)\cos(2\pi s)$ on the support shows $|m_u|\le x-\sin(\pi x)/\pi$.

Let $\delta=1-x\le1/4$. Concavity gives $\sin(\pi\delta)/\pi\ge3\delta/4$, hence $|m_u|\le L=1-7\delta/4$. The convex function $h(m)=m^2+(x-m)/3$ attains its maximum on $[0,L]$ at an endpoint. We have $h(0)=x/3\le x^3$ and
$$
 x^3-h(L)=\delta(1/4-\delta/16-\delta^2)\ge 11\delta/64 .
$$
This bounds the whole interval, including arbitrarily close to resonance.

## One period and above

Let $z_b(s)=\int_0^s e^{i\theta t}b(t)\,dt$. Closure gives $z_b(1)=z_b(0)=0$. The Green formula expresses $B_\theta$ as the imaginary part of $\int(z_a'\bar z_b+z_b'\bar z_a)/(2\theta)$. Each z inside the integral may be centered at its mean since the derivative of the other curve integrates to zero. The periodic Wirtinger inequality gives $\|z-\bar z_{\rm mean}\|_2\le\|z'\|_2/(2\pi)$, where the centered quantity is the curve minus its time average. Hence $|B_\theta|\le1/(2\pi\theta)\le1/(4\pi^2)$ for $\theta\ge2\pi$. At $\theta=2\pi$ and $a=b=1$, $X=(1-\cos(2\pi s))/(4\pi^2)$ gives $B=1/(4\pi^2)$ directly.

## A weak-field time scale

Take an ideal 1 kg shell with a single 1 kg effective radial mass, areal radius 0.1 m and two central clock gaps of 1 eV. In the weak static field, the force difference of either transition from the redshift coupling is $|F|=\Delta E\, GM/(R^2c^2)\simeq1.19\times10^{-44}$ N. The bound is **$3.40\times10^{-56}(T/\mathrm{s})^3$ radians**. One radian through this closed harmonic radial mechanism would require at least $3.09\times10^{18}$ s at those parameters. The sharp coefficient permits arbitrary resonance tuning in the model. Achieving a given force, coherence time and stable material response is an independent physical question. The large dimensionless contrast for the original strongly compact shell uses a different mass gap and geometry. [Original shell scale in SI](https://github.com/the-omega-institute/trureturing-experiments/issues/1044#issuecomment-7451674820) · [CODATA constants](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf)

Run `python3 experiments/quantum-geometry/interior-clock-mass/closed_force.py`. The replay propagates piecewise constant inputs, enforces both endpoint conditions and maximizes over independently chosen pairs of six-interval controls at nine sample frequencies. The written argument supplies the continuous-frequency and arbitrary-waveform result. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1050)

A finite pulse that closes this design mode can still reduce the Ramsey visibility through a band of other modes. A four-segment example bounds the visibility product needed for a specified design-mode phase. [Thermal-band replay](broadband-visibility.md)
