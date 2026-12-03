# A finite-height actual zeta zero in the physical two-clock gauge square

Under RH, the nineteen-site shell with the fixed 49-point monic cubic has an actual positive zeta zero in its certified gauge tolerance square at a finite height. Put
$$
h=6\times10^{-19},\qquad T_0(h)=\exp\!\left(\frac{200}{h}\,e^{2/h}\right),\qquad
q=96904817314185691113.
$$
For every real $S\ge T_0(h)$ there is a zero $\zeta(1/2+i\gamma)=0$ with
$$
 S<\gamma<S+\frac{2\pi(q+3)}{\alpha}
$$
whose two shell clocks are within $\delta=4\times10^{-19}$ radians of the certified center in their respective circles. In particular a hit occurs below the explicit integer
$$
 2^{\,2^{5000000000000000013}}+1550477077026971057856 .
$$
Across this square all three gauge components, the two projected differences, and the common residual meet the fixed tolerance $10^{-6}$ in $2\pi\alpha_i^{-1}$ units. The same unit $74360441291582$ GeV is used at all these heights. All nine bridge masses exceed $1$ TeV and lie below $\sqrt{4\pi}\,v$. The result is a written proof using the frozen RH declaration, with directed numerical certificates for the shell model and clock rotation. It establishes a tolerance hit. The hitting ordinal and exact matching at an actual zero remain undetermined. [Frozen RH][rh] · [Certified physical square][physical] · [Replay](replay.py) · [Certificate](certificate.json)

## A uniform short-interval bound under RH

For $0<h\le1$ use $\operatorname{sinc} z=\sin(z)/z$ with its entire continuation. Define the real sign-changing test and its even translate by
$$
 g_h(y)=(1-(y/h)^2)\operatorname{sinc}^4(y/h),\qquad
 f(x)=g_h(x-t_0)+g_h(x+t_0).
$$
This choice has $A=1$. It is entire with $O((1+|\operatorname{Re}x|)^{-2})$ decay in every fixed horizontal strip for each $h,t_0$. On the real line $g_h(y)\le0$ at $|y|\ge h$. Also $|g_h(y)|\le 1$ for $|y|\le h$ and $|g_h(y)|\le h^2/y^2$ outside, so $\|g_h\|_1\le 4h$.

Use the angular transform $C_F(v)=(2\pi)^{-1}\int_{\mathbb R}F(t)e^{-itv}\,dt$. Let $Q$ be the fourfold convolution of the density $\tfrac12\mathbf 1_{[-1,1]}$. Its even spline has support $[-4,4]$, with $Q(x)=(32-12x^2+3x^3)/96$ for $0\le x\le2$ and $Q(x)=(4-x)^3/96$ for $2\le x\le4$. The characteristic integral of the single density is $\operatorname{sinc}$, so $C_{g_h}(v)=h(Q+Q'')(hv)$. This follows by twice integrating by parts in the Fourier inversion of $Q$, which is $C^2$ and compactly supported. Hence
$$
 C_f(v)=2\cos(t_0v)\,h(Q+Q'')(hv),\qquad
 C_{g_h}(0)=h(1/3-1/4)=h/12,\qquad C_f(0)=h/6.
$$
The transform vanishes for $|v|>4/h$. [Pinned angular convention and spline][explicit]

Write $D(t)=\operatorname{Re}\psi(1/4+it/2)-\log\pi$. The Guinand–Weil formula in this convention gives
$$
 \sum_\rho f\big((\rho-1/2)/i\big)
 = f(i/2)+f(-i/2)+\frac1{2\pi}\int_{\mathbb R} f(t)D(t)\,dt
 -\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
     \big(C_f(\log n)+C_f(-\log n)\big).
$$
The strip decay meets the formula's hypotheses and the sum converges absolutely by $N(T)=O(T\log T)$. It includes both ordinate signs and analytic multiplicity. The identity applies even for complex zero parameters. The frozen declaration `riemannHypothesis : RiemannHypothesis` puts all the nontrivial zeros on the line, so each argument $(\rho-1/2)/i$ is real and the sign of $g_h$ applies. [Guinand–Weil, Lemma 5 and proof][gw] · [Frozen declaration][rh]

**Prime powers.** The transform satisfies $|C_f(v)|\le 4h/\pi$. Only $2\le n\le e^{4/h}$ occur, with $\Lambda(n)\le\log n\le 4/h$. The sum of $n^{-1/2}$ up to $e^{4/h}$ is at most $2e^{2/h}$ by integral comparison. The absolute prime-power contribution is bounded by $(64/\pi)e^{2/h}<22e^{2/h}$.

**Poles.** For $u=(\pm i/2\pm t_0)/h$ one has $|\operatorname{Im}u|=1/(2h)$. If $|u|\ge1$, use $|\sin u|\le e^{|\operatorname{Im}u|}$ and $|1-u^2|\le2|u|^2$. If $|u|<1$, use $\operatorname{sinc}(u)=\tfrac12\int_{-1}^1e^{isu}\,ds$ and $|1-u^2|\le2$. Either bound gives $|g_h(hu)|\le 2 e^{2/h}$. Thus $|f(i/2)+f(-i/2)|\le8e^{2/h}$ uniformly in $t_0$.

**Archimedean term.** For $\operatorname{Re}z=1/4$,
$$
 \left|\psi(z)-\log z\right|\le4 .
$$
Indeed $\psi(z)=\lim_{N\to\infty}(\log N-\sum_{n=0}^{N-1}(z+n)^{-1})$. Comparing the sum to $\int_0^N(z+x)^{-1}dx=\log(z+N)-\log z$ gives an error at most $\int_0^N|z+x|^{-2}dx\le4$ by the derivative bound on each unit cell. The principal logarithm is used on the right half-plane. For $z=1/4+it/2$ one has $(1+|t|)/6\le|z|\le1+|t|$, by taking the maximum of $1/4$ and $|t|/2$ for the lower bound. Consequently
$$
 |D(t)-\log(1+|t|)|\le 4+\log(6\pi)<8 .
$$
For $t_0\ge0$, the triangle inequality in both directions gives $|\log(1+|t_0+y|)-\log(1+t_0)|\le\log(1+|y|)$. Since $D$ and $g_h$ are even, the archimedean term is $\pi^{-1}\int g_h(y)D(t_0+y)\,dy$. Inserting the signed integral $\int g_h=\pi h/6$ yields
$$
 \frac1{2\pi}\int f(t)D(t)\,dt=\frac h6\log(1+t_0)+E,\qquad
 |E|\le\frac{2h}{\pi}(17+2\log 2)<13h .
$$
For the last bound put $u=|y|/h$. Use $\log(1+|y|)\le\log2$ on $[0,1]$ in $u$, and $\log(1+|y|)\le\log2+\log u$ on $[1,\infty)$. The two tail integrals of $u^{-2}$ and $u^{-2}\log u$ both equal one. [Digamma series, DLMF 5.7.6][digamma]

The zero sum is therefore strictly greater than
$$
 \frac h6\log(1+t_0)-13h-30 e^{2/h}.
$$
At $t_0\ge T_0(h)$ this is positive, since $(200/6-30)e^{2/h}-13h\ge(10/3)e^2-13>0$. If both open windows about $\pm t_0$ of half-width $h$ contained no zero, every term of the absolutely convergent sum would be nonpositive. Conjugation reflects the two windows, and $t_0>h$ ensures the positive window lies in positive heights. In particular every $t_0\ge T_0(h)$ lies at distance strictly less than $h$ from an actual positive ordinate on the critical line.

For $m=\lceil 3/h\rceil+13$, one has $T_0(h)<2^{2^m}$. In fact $\log 2>0.69$, so $3\log 2-2>0.07$ and $e^{(3\log 2-2)/h}>0.07/h$. Then $(\log2)2^m>0.69\cdot 2^{13}\cdot(0.07/h)e^{2/h}>(200/h)e^{2/h}$. Simonič's explicit $|S(t)|$ bound in Theorem 1 has leading coefficient $0.759282$ on $\log t/\log\log t$. Applied by bounding both endpoint errors by magnitude in the zero-count formula, that bound requires a leading $2\pi\cdot0.759282/h$ in $\log\log t$ for intervals of length $2h$. The sign-changing test gives a smaller threshold for the window used here. [Simonič, Theorem 1 and (10)][simonic]

## Converting the short interval into a two-clock hit

For the squared chords $d=244,724,804$ put $\theta_d=\arccos(1-d/1734)$, $\alpha=\theta_{724}-\theta_{244}$ and $\beta=\theta_{804}-\theta_{244}$. The positive ordinate has physical angles $(\alpha\gamma,\beta\gamma)$ modulo $2\pi$. The alternate convention $(a,a-b)/(2\pi)$ in the prime-phase reference gives the same torus, with the indicated change of coordinates. The pinned independence proof makes $r=\beta/\alpha$ irrational. [Physical clock definitions and independence][clocks] · [Alternate clock convention][primeclock]

Fix any target $(a_0,b_0)$ modulo $2\pi$ and $S\ge T_0(h)$. The first angle equals $a_0$ at times separated by $P=2\pi/\alpha$. Choose the first such time $t_*$ at or above $S+h$. At the $q$ times $t_*+jP$ for $0\le j<q$, the second angles in turns have the form $u+jr\bmod 1$. If $p/q$ is a convergent, its coprime residues $jp\bmod q$ give the equally spaced grid. Since $|r-p/q|<1/q^2$, each actual angle in turns differs from its grid angle by less than $1/q$. Every target angle in turns is within $1/(2q)$ of one grid angle, so the rotation segment has covering radius at most $3/(2q)$ turns and gap at most $3/q$ turns. At some chosen time $t_0$ the second-angle error is at most $3\pi/q$ radians.

The replay encloses $r$ between two consecutive rationals with denominator $10^{60}$ and uses their identical continued-fraction prefix to certify the convergent
$$
 \frac pq=\frac{109996850203166559866}{96904817314185691113},
 \qquad q>\frac{12\pi}{\delta},\qquad
 \frac25<\alpha<\beta<\frac12 .
$$
Rounding $t_0$ to a zero in $(t_0-h,t_0+h)$ perturbs the first angle by less than $\alpha h$ and the second by less than $\beta h$. The replay verifies $3\pi/q+h/2<\delta$. The zero height is greater than $S$, and $t_0+h<S+qP+2h<S+(q+3)P$. The result holds for every square center. For the stated $h$ the replay certifies $P(q+3)<16(q+3)=1550477077026971057856$. [Rational enclosures and continued fraction](certificate.json)

## Physical inputs and scope

The chosen target is the center certified at the public physical root near $(2.45184315645915346,-0.25942912575946915)$ radians. The immutable replay uses the exact dyadic midpoints of the 256-bit balls for the printed center decimals. Its contraction root square has half-width $10^{-21}$, and its tolerance square about the same center has half-width $4\times10^{-19}$. It verifies the signed shell against the pinned graph, recomputes the 49-point cubic, and bounds the one-loop heavy matching with coupled light running. At actual heights $\gamma\ge100000$, it uses $u(\gamma)=1-2/(4\gamma^2+1)$ and fixes the common mass unit to exactly $74360441291582$ GeV. The proof here places the hit above that floor. The largest upper bounds on the individual, $L$-projected, $w$-projected and mean residual magnitudes are respectively $1.638\times10^{-9}$, $8.13354\times10^{-7}$, $1.4950\times10^{-8}$ and $9.97\times10^{-10}$. The lightest mass is at least $1546$ GeV and the largest $m/v$ is at most $3.412475$. These are bounds throughout the tolerance square and the whole stated tail. [Public physical proof and replay][physical] · [Original joint projections][joint] · [Independent cubic selection][selector] · [Operator conventions][range]

| Original question | Scope of this result and remaining derivation |
| --- | --- |
| Q1. Gauge thresholds and Higgs scale | The same actual zero supplies both clocks and all gauge tolerances in the prescribed heavy and light truncation, with nine masses in the model window. The common action still has to select the background, phase and dimensionful mass unit, derive scheme-consistent heavy and mixed matching, and predict the Higgs and electroweak scales. |
| Q2. Interacting Weyl operator and three generations | The three positive directions per heavy charge come with three negative directions. The interacting Weyl operator and measure, mirror exclusion, and an index forcing exactly three light generations remain open. |
| Q3. Light flavor and baryon violation | Derive the light Yukawa maps, CKM, PMNS and neutrino observables, and the proton decay amplitude or exact selection rule from the action. The bounds concern heavy bridge eigenvalues. |
| Q4. Continuum gravity and positive vacuum term | Derive the Lorentzian helicity-two limit, Newton normalization and positive vacuum scale from the same action. |

Complete first-principles solutions of the four original questions remain at **0/4**. [Original four questions][questions]

## Replay

Use Python 3.12.13 with python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. Run the following from this directory.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

The program checks SHA-256 for each pinned input and regenerates the entire physical certificate before computing the clock margin and integer height bound. The optional argument `--pins DIRECTORY` reads the same files offline at `<commit>/<research-relative path>`. The analytic zero-window proof above and the coordinate certificate together give the existential bound.

[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[gw]: https://arxiv.org/pdf/1309.1526v1
[explicit]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[digamma]: https://dlmf.nist.gov/5.7.E6
[simonic]: https://arxiv.org/pdf/2010.13307v2#page=3
[clocks]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md
[primeclock]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-two-clocks-prime-phases.md
[physical]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[joint]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[range]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
