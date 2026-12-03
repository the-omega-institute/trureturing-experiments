# Cutoff dependence of the bare Regge variance on actual zeta ordinates

For the fixed cubic nineteen-point Behrend model, the mean bare Regge coefficient $b$ converges under the original two translated $\operatorname{sinc}^4$ windows. Its variance grows as $T\log T$. Replacing the fourth powers by sixth powers at the same centers and scale gives a finite limiting variance. The asymptotic is a written derivation from unconditional zero-counting and fixed-frequency results. The finite examples use directed Arb enclosures. [Original window and site return][window] · [Bare Regge model][regge] · [Certificate](certificate.json)

## Height law and fixed coefficient

Let $\gamma$ run over the positive nontrivial zeta-zero ordinates, counted with analytic multiplicity. For $c=1024$, $s=128$, and $r=4,6$, use
$$
 W_r(t)=\operatorname{sinc}^{r}((t-c)/s)+\operatorname{sinc}^{r}((t+c)/s),
 \qquad \operatorname{sinc}(x)=\sin(x)/x,\quad \operatorname{sinc}(0)=1 .
$$
For $D_r(T)=\sum_{0<\gamma\le T}W_r(\gamma)>0$, select an included zero with probability $W_r(\gamma)/D_r(T)$. All sums and normalizers here use positive heights. At the resulting clock the grounded neutral site has return probability $P(t)=(145+17\cos(t\log19))/162$. Conditioning on observing return after the clock draw changes the weights to $W_rP$. [Pinned clock and shell][window]

At the central inputs of the one-loop $SU(5)\times SU(10)$ matching, with $g_{10}/g_5=1$ and $M_P=1.22089\times 10^{19}\,{\rm GeV}$, the pinned bare coefficient is
$$
 b(t)=K(u(t))(t^2+d),\qquad d=30+\tfrac14+\tfrac2{15},
 \quad u(t)=1-\frac{1}{2(t^2+1/4)},
 \qquad K(u)=\frac{2\pi}{(3\sqrt5/2)M_P^2}
 \left(\frac{v(E_{\rm cub}(u))}{g_{\rm low}(E_{\rm cub}(u))}\right)^2.
$$
The rational cubic response $E_{\rm cub}$ has no poles on $[0,1]$, is positive at 0, and has positive derivative on $[0,1]$. The checker verifies these claims by exact root counts and directed endpoint evaluation. The matching gives $v/g_{\rm low}\propto E_{\rm cub}^{260/7}$ with a fixed positive proportionality constant. Thus $K$ is positive, increasing and smooth near $1$. With $k=K(1)>0$ and $0<u(t)<1$ for $t\ge14$, it follows that
$$
 b(t)\le k(t^2+d),\qquad b(t)=kt^2+O(1),\qquad b(t)^2=k^2t^4+O(t^2).
$$
The window, grounded return and bare coefficient are prescribed model ingredients. [Regge and matching assumptions][regge]

## Asymptotic at fixed window parameters

The normalization $D_4=\sum_{\gamma>0}W_4(\gamma)$ is positive and finite since $W_4(t)=O(t^{-4})$ and $N(T)=O(T\log T)$. The first moment converges since $W_4(t)b(t)=O(t^{-2})$. At large positive $t$,
$$
 t^4W_4(t)=s^4[\sin^4((t-c)/s)+\sin^4((t+c)/s)]+O(t^{-1}).
$$
Partial summation bounds the total error over $\gamma\le T$ by $O(\log^2 T)$. Expanding $\sin^4 x=(3-4\cos(2x)+\cos(4x))/8$ gives the combined constant $3/4$ and fixed nonzero angular frequencies $2/s,4/s$. For fixed $\omega>0$, the unconditional ordinate form of Landau's formula gives
$$
 \sum_{0<\gamma\le T}e^{i\omega\gamma}
 =-\frac{\Lambda(e^\omega)}{2\pi e^{\omega/2}}T+O_\omega(T/\log T),
$$
where $\Lambda(x)=0$ unless $x$ is an integer prime power. Both $e^{2/s}$ and $e^{4/s}$ lie between 1 and 2. Negative frequencies follow by conjugation and translations contribute constant phases. Consequently
$$
 \sum_{0<\gamma\le T}\gamma^4W_4(\gamma)
 =\frac{3s^4}{4}N(T)+O(T/\log T+\log^2 T)
 \sim \frac{3s^4}{8\pi}T\log T.
$$
This uses cancellation at the fixed frequencies. A single partial summation with the $O(\log T)$ zero-counting error would only bound the oscillatory terms by $O(T\log T)$. [Unconditional fixed-frequency formula][landau] · [Zero counting][count]

Replacing $b(\gamma)^2$ by $k^2\gamma^4$ in the weighted sum has bounded error. Also $D_4-D_4(T)=O(T^{-3}\log T)$ and the squared mean remains bounded. Therefore
$$
 \operatorname{Var}_{4,T}(b)
 =\frac{3s^4k^2}{4D_4}N(T)+O(T/\log T)
 \sim\frac{3s^4k^2}{8\pi D_4}T\log T.
$$
Multiplying the leading trigonometric polynomial by $P$ changes its constant coefficient to $(145/162)(3/4)$. All terms from multiplication by the cosine carrier are nonconstant since $\log19>4/s$. Their sum is $O(T)$, including the prime-19 term. With $D_4^P=\sum_{\gamma>0}W_4(\gamma)P(\gamma)>0$,
$$
 \operatorname{Var}_{4,T}(b\mid{\rm return})\sim
 \frac{3s^4k^2}{8\pi D_4^P}\frac{145}{162}T\log T .
$$
The first moment under this law and the covariance of $b$ with $P$ both converge since $P$ is bounded.

For $r=6$, $W_6(t)b(t)^2=O(t^{-2})$. The second-moment tail is $O(T^{-1}\log T)$, and the first-moment and mass tails are $O(T^{-3}\log T)$ and $O(T^{-5}\log T)$. These bounds give variance convergence with $O(T^{-1}\log T)$ error, both before and after return conditioning. Changing the exponent also changes the probability law at finite heights.

## Finite outward intervals

| Window power | Height | Mean of `b` | Variance of `b` | Mean site return | Variance of `b` given return |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 2048 | [0.020160927623, 0.020160927624] | [0.000017732981, 0.000017732982] | [0.881128794316, 0.881128794317] | [0.000017733240, 0.000017733241] |
| 4 | 8192 | [0.020176967248, 0.020176967249] | [0.000021178061, 0.000021178062] | [0.881129280663, 0.881129280664] | [0.000021190929, 0.000021190930] |
| 6 | 2048 | [0.020051635958, 0.020051635959] | [0.000011248062, 0.000011248063] | [0.881135235546, 0.881135235547] | [0.000011248204, 0.000011248205] |
| 6 | 8192 | [0.020051738832, 0.020051738833] | [0.000011258545, 0.000011258546] | [0.881135241607, 0.881135241608] | [0.000011258728, 0.000011258729] |

The unconditioned fourth-power variance increases by about 19.4% between the two heights, and the sixth-power variance increases by about 0.093%. The 8192 prefix and the analytic tail bound enclose the sixth-power limiting variance in [0.000011258500, 0.000011263071], and its return-conditioned counterpart in [0.000011258676, 0.000011263864].

The fourth-power coefficient of `T log T` for the unconditioned variance lies in [0.000000000052921751, 0.000000000052921882]. After conditioning on return it lies in [0.000000000053758534, 0.000000000053758684].

The replay checks the SHA-256 of each immutable input and verifies the actual-ordinate word in each paired record against a FLINT critical-line zero. Disjoint boxes and total counts of 1,561 and 8,049 certify completeness and simplicity at the tested cutoffs. The smooth-height word plays no part in the arithmetic. The asymptotic uses all positive ordinates with analytic multiplicity without assuming RH. [Immutable height pairs and source checker][heights] · [FLINT zero isolation and count][flint]

The limiting intervals use Corollary 1.2 of Hasanalizade, Shen and Wong, which gives
$\left|N(t)-\frac{t}{2\pi}\log\frac{t}{2\pi e}\right|\le R_0(t)=\frac25\log t+10$ for $t\ge e$. Stieltjes integration by parts for $p>1$ gives
$$
 \sum_{\gamma>T}\gamma^{-p}
 \le \frac{\log(T/(2\pi))+1/(p-1)}{2\pi(p-1)T^{p-1}}
     +\frac{2R_0(T)+2/(5p)}{T^p}.
$$
The first term integrates the derivative of the zero-count main term. The absolute errors from the endpoint and integral are bounded by $T^{-p}R_0(T)$ and $p\int_T^\infty t^{-p-1}R_0(t)\,dt$. For $T>c$ and $j=0,1,2$,
$$
 W_r(\gamma)b(\gamma)^j
 \le s^r[(1-c/T)^{-r}+1]\,[k(1+d/T^2)]^j\,\gamma^{-(r-2j)}
 \qquad(\gamma>T).
$$
For every summable moment, enclose its omitted tail between zero and the resulting bound. This upper bound also holds with a factor of $P$ since $0\le P\le1$. Dividing the enclosed moments and subtracting the squared mean gives the variance brackets. [Explicit count inequality][count]

## Interpretation and scope

At a fixed zero with fixed inputs, $b$ is a scalar and its dispersion under a point mass on that zero is zero. The intervals bound numerical error in the moments of a specified population. They assign no measurement uncertainty to $G$, gauge inputs or spacetime curvature. For independent clock draws and site measurements the observed binary return has variance $\bar P(1-\bar P)$, with $\bar P=\mathbb E[P]$. The variance of $P$ describes variation of the conditional probability across clocks. The proper-time cutoff in the pinned heat coefficients has its own specification, independent of the height $T$ used in these sums. [Regge proper-time law][regge]

For $W_4$, treating the finite-cutoff variance as an intrinsic finite fluctuation is a cutoff artifact. The limiting height law exists and its $b$ variance is infinite. Independent draws from that law give a finite sample variance at each finite sample size and divergence almost surely as sample size grows. The strong law gives convergence of the sample mean, while the liminf of the empirical second moment is at least the expectation of each bounded truncation of $b^2$. Those expectations tend to infinity. A finite height $T$ derived from a physical model would give a dispersion conditional on that model. The $W_6$ result gives convergent dispersion under a different prescribed law. [Clock and window prescription][window]

- **Q1.** The pinned central one-loop matching is an input. The charged thresholds, higher loops, Higgs mass and electroweak scale remain to be derived from the microscopic action.
- **Q2.** The chiral Weyl operator, evasion of doubling and the index selecting three families remain open.
- **Q3.** The charged Yukawa matrices, CKM and PMNS mixing, neutrino masses and proton selection rule remain open.
- **Q4.** The calculation establishes the sensitivity of dispersion in the *bare* inverse Newton coefficient to the choice of clock law. A common-action prediction still requires a clock law or deterministic selection, the Regge identifications, the absolute vacuum normalization and a Lorentzian limit giving massless helicity-two propagation and the positive vacuum scale. [Original four problems][questions]

## Replay

Use Python 3.12.13, NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0 (FLINT 3.6.0).

~~~sh
python3 -B replay.py | diff - certificate.json
~~~

For an offline replay, place the five immutable input files named in <code>replay.py</code> in one directory and pass <code>--pins DIRECTORY</code>. The certificate specifies the integer units for each outward endpoint. [Replay source](replay.py)

[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/tree/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[landau]: https://arxiv.org/pdf/0805.2745v3#page=4
[count]: https://arxiv.org/abs/2107.06506v1
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[flint]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#zeros-of-the-riemann-zeta-function
