# How much proper-time spread must one common lapse produce?

Prepare an equally spaced eight-level test clock with Hamiltonian $H|j\rangle=j\hbar\omega|j\rangle$, $j=0,\ldots,7$. Hold it for the same reference time in each run. Suppose its only uncalibrated evolution is a common proper-time offset $\delta\tau$ drawn independently of clock preparation and readout. This is a possible model of an unresolved classical geometry. In a static shell it can arise by varying the central lapse from run to run. In other apparatus the same calculation applies to ordinary oscillator timing noise. Use an independent phase reference to remove a specified deterministic evolution. The measured, normalized complex Ramsey coherence at gap $k\hbar\omega$ is then $c_k=\mathbb E e^{ik\omega\delta\tau}$, using a fixed sign convention. The §39.13 pinching law on the clock energy labels requires $c_1=\cdots=c_7=s$, $0\le s\le1$. Visibility magnitudes alone allow unknown relative phases. [Shell clock and its equally spaced lapses](../world-operator-shell-clock.md) · [Proper time and clock interference](https://doi.org/10.1038/ncomms1498)

At $s=3/8$, the minimum radius about the reference is approximately **0.436670222 clock cycles** and the minimum RMS excursion is approximately **0.226381206 cycles**. Both values can be attained simultaneously. Another exact consequence is that at least **15/64 of trials** must exceed a quarter cycle in absolute excursion. This fraction has a separate attaining law. An independent timing calibration with a smaller tail would exclude the common-lapse explanation at that operating point.

## The smallest radius and RMS excursion

Write $\theta=\omega\delta\tau$ and $x=\cos\theta$. Real Ramsey readings fix $\mathbb E T_k(x)=s$ for $1\le k\le7$, where $T_k(\cos\theta)=\cos k\theta$. These prescribe the expectation of every polynomial through degree seven. The reference measure on $x$ is a mixture with weight $s$ at 1 and weight $1-s$ in the arcsine law, the image of uniform angle under cosine. Symmetrization in the angle realizes zero imaginary parts. Wrapping the angle to $[-\pi,\pi]$ gives the smallest possible absolute excursion at a given $x$.

For $s<1$ put $a=s/(1+6s)$ and $P=T_4-a(1+2T_1+2T_2+2T_3)$. This polynomial is orthogonal to $1,T_1,T_2,T_3$ for the reference measure. Indeed the Dirichlet kernel in parentheses evaluates integration against each of these four polynomials to its value at 1 under the arcsine law, and $(1-s)a=s(1-7a)$. Let $x_1<\dots<x_4$ be the roots of $P$. The four-node Gaussian quadrature with positive weights $w_i$ reproduces the seven moments. Explicitly, with $L_i$ the cardinal cubic equal to one at $x_i$ and zero on the other nodes, $w_i=\mathbb E L_i^2$. Polynomial division by $P$ and orthogonality give exactness up to degree seven. [Gaussian quadrature](https://dlmf.nist.gov/3.5#v)

Any distribution supported on $x>x_1$ would give a positive expectation of $(x-x_1)L_1(x)^2$, since $\mathbb E L_1^2=w_1>0$. Quadrature gives zero. Consequently the essential supremum of $|\theta|$ is at least $\arccos x_1$. The law assigning $w_i/2$ to each of the angles $\pm\arccos x_i$ reaches the bound and gives all seven complex responses.

The same law minimizes $\mathbb E\theta^2$. Put $F(x)=(\arccos x)^2=4[\arcsin\sqrt{(1-x)/2}]^2$. The positive power series in $1-x$ implies $F^{(8)}(x)\ge0$ on $(-1,1)$. Its degree-seven Hermite interpolant with double contacts at the four nodes is below $F$ throughout the interval by the interpolation remainder, with the endpoint inequalities following by continuity. Its expectation under every feasible law is $\sum_i w_i F(x_i)$. Any unwrapped angle obeys $\theta^2\ge F(x)$. At $s=1$ the zero offset realizes radius and RMS zero. [Arcsine series](https://dlmf.nist.gov/4.24#E1)

At $s=3/8$ the nodal polynomial is proportional to $208x^4-24x^3-220x^2+12x+29$. The extremal positive angles in radians are 0.177809722, 1.138007414, 1.945913157 and 2.743679921. Their weights **per sign** are respectively 0.259515010, 0.081670167, 0.079624647 and 0.079190176.

## A tail bound with measurement errors

Set $u=1/\sqrt2$. For $Q(x)=\sum_{j=0}^6 b_j T_j(x)$ take
$$
(b_0,\ldots,b_6)=\left(\tfrac38,-\tfrac14-\tfrac u2,\tfrac3{16},\tfrac{3u-1}8,-\tfrac18,\tfrac{u-1}8,\tfrac1{16}\right).
$$
This polynomial satisfies $Q(x)\le{\bf1}_{x<0}$ on $[-1,1]$. Substitution gives values $1,1,0,0,0$ at $-1,-u,0,u,1$ and zero derivatives at $\pm u$. Rolle's theorem supplies the three remaining derivative roots in $(-1,-u),(0,u),(u,1)$. The polynomial decreases from 1 to 0 on $(-u,0)$, and its five distinct derivative roots give the signs on each of the other intervals. This proves the bound including at the threshold. Thus any measured real responses give
$$
\Pr\!\left(|\omega\delta\tau|>\pi/2\right)\ \ge\ \Pr(\cos\theta<0)\ \ge\ b_0+\sum_{k=1}^6 b_k\,\operatorname{Re}c_k .
$$
For the exact equal responses the right-hand side is $3(1-s)/8$ because $Q(1)=0$. Draw the eight equally spaced angles $j\pi/4$ wrapped about zero with weights $(1-s)/8+s{\bf1}_{j=0}$. Exactly three of the grid points are strictly outside the quarter cycle. The bound is attained even when the seventh harmonic is imposed. If all six measured real responses are within $\epsilon$ of $s$ (including simultaneous measurement uncertainty), subtract $(5/8+3u/4)\epsilon$. At $s=3/8$ and $\epsilon=0.01$ the required fraction still exceeds **0.22282169**. Confidence in a real exclusion also requires an independent upper confidence limit on the timing tail on the same ensemble.

## Interpreting the calibration in a shell

For a clock of gap frequency $\nu=\omega/(2\pi)$ in Hz, the radius and RMS in seconds are the reported numbers of cycles divided by $\nu$. For the static shell model with central lapse $k\in[1/2,3/4]$ relative to infinity and a reference fixed at $5/8$, $\delta\tau=(k-5/8)T$ implies $|\delta\tau|\le T/8$. At $s=3/8$ the constrained explanation therefore requires $\nu T\ge8\arccos(x_1)/(2\pi)$, whose right-hand side is approximately 3.49336177. We allowed arbitrary timing laws in obtaining the sharp extrema. Restricting $k$ to eight specified shell equilibria can strengthen the exclusion. This is a conditional prediction for a calibrated clock. It requires measured spacings, phase-sensitive readout across the gaps, a stable reference, a common ensemble, and a bound on nongravitational detuning. The astronomical or laboratory origin of a timing distribution needs separate evidence. [Independent timing information in a shell](../clock-rate-tomography/README.md)

Run *python3 experiments/quantum-geometry/redshift-attribution/lapse_spread.py* from the repository root. It constructs both extremal distributions, directly evaluates all 64 clock coherences and reconstructs the tail witness in the original phase variable. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1148)
