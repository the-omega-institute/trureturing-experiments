# Repeated prime-19 returns and the bare Newton target

The fixed neutral return can drive the weighted bare Regge mean above 1 on the full population of positive zeta-zero ordinates. The crossing holds for every integer $n\ge112{,}000{,}000{,}000$ under the reset protocol below. On the first 8,049 positive ordinates, every nonnegative nondecreasing response to the same return likelihood has mean at most $0.442934829428655100$. The evidence consists of a written proof and directed Arb arithmetic. [Certificate](certificate.json) · [Replay](replay.py)

## Fixed readouts and the reset protocol

Count the ordinates $t=\operatorname{Im}\rho>0$ of the nontrivial zeta zeros with analytic multiplicity. The pole-grounded neutral shell with the prepared site $s=(13,13,23)$ gives the squared spectral weights $1/18,17/18$ on eigenvalues $1,19$. Evolution with the prescribed clock $B^{it}$ gives the squared overlap $P(t)$, and the prescribed window supplies the unnormalized prior weight $W(t)$.
$$
 P(t)=\frac{145+17\cos(t\log19)}{162},\qquad
 W(t)=\operatorname{sinc}^{4}\!\frac{t-1024}{128}
       +\operatorname{sinc}^{4}\!\frac{t+1024}{128},
 \qquad \operatorname{sinc}x=\frac{\sin x}{x},\quad \operatorname{sinc}0=1 .
$$
The two shifted sines cannot vanish together, since their arguments differ by $16\notin\pi\mathbb Z$. Thus $W(t)>0$ everywhere on the real line. The exact bounds on $P$ are $64/81\le P\le1$. [Fixed window and neutral shell return][return]

The bare Regge prescription identifies the lattice spacing with $1/v$, the tree color stiffness with $1/g_{\rm low}^{2}$, and $b(t)=M_{\rm bare}(t)^2/M_P^2$. The replay evaluates the pinned functions
$$
 u(t)=1-\frac{1}{2(t^2+1/4)},\qquad \epsilon(t)=E_{\rm cub}(u(t)),\qquad
 b(t)=\frac{(v/g_{\rm low})^2}{M_P^2}\frac{2\pi}{3\sqrt5/2}
          \left(t^2+30+\frac14+\frac{2}{15}\right).
$$
Here $E_{\rm cub}$ is the fixed rational cubic response from squared chord lengths $d$ with weights $(12/d)^3$, and $v/g_{\rm low}$ is the prescribed central-input matching, proportional to $\epsilon^{260/7}$. The replay imports the pinned matching and bare scale functions, checks the central inputs and Planck mass, and repeats the exact polynomial sign check for $E_{\rm cub}$. Since the first ordinate exceeds 14, $u(t)\in(0,1)$ and its derivative is positive throughout the population. Positivity and monotonicity of $E_{\rm cub}$ and of the last factor give $b(t)>0$ and increasing. In particular $b(t)>1.26$ above 8192 and $b(t)<2\cdot10^{-8}t^2$ there, the latter using $E_{\rm cub}(1)$ as an upper bound. Both readouts depend on the ordinate alone. [Bare term and fixed matching][regge]

Draw one hidden ordinate with probability $W(t)/D_0$, where $D_0=\sum_t W(t)$. Keep that ordinate fixed through all trials and reset the neutral preparation between trials. Conditional independence given $t$ makes the probability of $n$ consecutive successes $P(t)^n$. Bayes' rule gives the acceptance probability $A_n$ and the conditional mean $m_n$.
$$
 D_n=\sum_t W(t)P(t)^n,\qquad
 A_n=\frac{D_n}{D_0},\qquad
 m_n=\mathbb E[b\mid n\text{ successes}]
     =\frac{\sum_t W(t)P(t)^n b(t)}{D_n}.
$$
An ideal rank-one projective success on the isolated shell prepares the same site state for the next trial. Any implementation without a stipulated reset must determine the post-measurement state and account for backaction on the degrees of freedom relevant to future trials to justify this likelihood.

## Every finite likelihood cut

Take all 8,049 ordinates through $T=8192$. The input contains 48-bit dyadic enclosures. Its original verification checks disjoint critical-line boxes, the total zero count including multiplicity through $8192$, and the first excluded ordinate above the cutoff. The replay uses the actual-ordinate column. [Pinned dyadic enclosures and origin verification][heights]

Write $P_1>\cdots>P_{8049}$ in decreasing likelihood order. The replay verifies every adjacent ordering with disjoint Arb balls. For any finite nonnegative nondecreasing response $f$ on these likelihoods with positive total weight, let $a_i=f(P_i)-f(P_{i+1})$ for $i<8049$ and $a_{8049}=f(P_{8049})$. Each $a_i\ge0$. Since $f(P_j)=\sum_{i\ge j}a_i$, the conditional mean is a convex combination of the means of the nonempty prefixes, with weights proportional to $a_i\sum_{j\le i}W_j$. A threshold response realizes each prefix mean. This includes $f(P)=P^n$ for every integer $n\ge0$.

For each of the 8,049 prefixes the replay certifies the strict inequality $\sum_{j\le i}W_jb_j<0.45\sum_{j\le i}W_j$. It also proves that the two-point prefix, consisting of ordinals 4342 and 5901, uniquely attains the maximum. Its mean is in $[0.442934829428655083,0.442934829428655100]$ and $1-P_{\max}$ is in $[2.20179232448205314,2.20179241050970371]\cdot10^{-10}$.

## Full-law existence and baseline

For $t>T$, put $K=128^4[(8/7)^4+1]$. Then $W(t)\le Kt^{-4}$, using $t-1024\ge 7t/8$. Let $N(x)$ count all positive ordinates through $x$. The explicit estimate
$$
 N(x)=\frac{x}{2\pi}\log\frac{x}{2\pi e}+R(x),
 \qquad |R(x)|\le R_0(x)=\tfrac25\log x+10\quad(x\ge e)
$$
follows from Corollary 1.2 of Hasanalizade–Shen–Wong. Stieltjes integration by parts gives
$$
 \sum_{t>T}t^{-2}
 =-\frac{N(T)}{T^2}+2\int_T^\infty N(x)x^{-3}\,dx
 \le \frac{\log(T/(2\pi))+1}{2\pi T}+\frac{2R_0(T)+1/5}{T^2}.
$$
Use $\pi>3$ and $\log T<91/10$ to get the rational upper bound $Z_2$ used in the replay. The omitted weight is at most $KZ_2/T^2$ and the omitted first moment at most $2\cdot10^{-8}KZ_2$. These are below 0.002229 and 0.002992, respectively. Combining this direct tail with the finite mass and moment gives
$$
 0.020176760104940564\le m_0\le0.020190746637693973<0.03 .
$$
Consequently $D_0$ and the first moment exist, all numerator sums are finite and strictly positive, and $(64/81)^n\le A_n\le1$. For $n\ge1$, $A_n<1$ since the first 8,049 ordinates have positive weight and probability strictly below 1. Thus $m_n$ is well defined and strictly positive for every finite $n$. [Explicit zero count, Corollary 1.2][count]

## Full-law crossing

Take $P_*=1-2^{-33}$, $P_{**}=1-2^{-34}$. The finite bound proves $P_{\max}<P_*<P_{**}<1$. For each fixed positive integer $k$, the Landau ordinate formula at $x=19^k$ gives $\sum_{0<t\le H} e^{ikt\log19}=O_k(H)$, unconditionally, and its conjugate covers the negative integers. As $N(H)\sim H\log H/(2\pi)$, Weyl's criterion gives equidistribution of $t\log19\bmod 2\pi$, with multiplicity. The phases with $P>P_{**}$ form an open arc of positive normalized length with boundary of measure zero. The corresponding actual ordinates therefore have positive counting density. [Landau ordinate formula and source references][landau]

For any such ordinate $t_h>T$, set $W_h=W(t_h)>0$. Write $D_{\le T}=\sum_{t\le T}W(t)$. The posterior low-height mass is at most
$$
 \Pr(t\le T\mid n\text{ successes})
 \le \frac{D_{\le T}}{W_h}\left(\frac{P_*}{P_{**}}\right)^n.
$$
Its exponential decay and $b(t)>1.26$ for $t>T$ imply $\liminf_{n\to\infty}m_n\ge b(T)>1.26$. The full law eventually strictly exceeds 1, while every response in the stated finite cone stays below 0.45. For any fixed $n$, increasing the cutoff to infinity recovers $m_n$ by convergence of the numerator and denominator. The fixed $8192$ restriction omits the contribution needed for the large-$n$ conclusion.

The replay isolates an explicit witness at ordinal 41439, inside $(34242.949270,34242.949292)$ by a critical-line enclosure and strip-wide zero counts of 41438 and 41439 at the endpoints. It certifies
$$
 t_h\simeq34242.9492817543,\quad 1-P(t_h)\simeq 3.29506319\cdot10^{-13},
 \quad W_h\simeq 2.46909871\cdot10^{-10},\quad b(t_h)\simeq22.20250759 .
$$
Every ordinate above $T$ contributes positively to $\sum_t(b(t)-1)W(t)P(t)^n$. The negative part below $T$ is bounded by $D_{\le T}P_{\max}^n$ since $b>0$. Dividing this bound by the contribution from the witness gives the ratio
$$
 \frac{D_{\le T}}{(b(t_h)-1)W_h}
 \left(\frac{P_{\max}}{P(t_h)}\right)^n .
$$
At $n=112{,}000{,}000{,}000$ the replay certifies that the logarithm of this ratio is below $-0.17505$. The ratio decreases with $n$, so this integer and all larger integers give $m_n>1$. The integer is a sufficient bound obtained from one witness. The proof leaves the least crossing time, the occurrence of exact integer equality, and any experimentally realized number of trials undetermined.

## Relation to the four original questions

- **Q1.** The calculation takes the central gauge matching as input. A common action must supply the charged thresholds, higher-loop closure and light Higgs observables.
- **Q2.** The neutral site return imposes no constraint on chiral families. The four-dimensional chiral operator, non-doubling and the three-family index still require derivation.
- **Q3.** The readout weighs an ordinate-only bare coefficient. Yukawa matrices, mixing, the neutrino mass operator and baryon-violation selection still require charged matrix elements from the common action.
- **Q4.** The result establishes a crossing of a conditional mean of the bare coefficient using the prescribed clock and window. The physical origin of the shared-height preparation and conditioning law, a normalized effective Einstein term, the positive vacuum scale and a Lorentzian massless helicity-two continuum limit still require derivation together. [Original four questions][questions]

## Replay

Use Python 3.12.13, NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0 (FLINT 3.6.0). From this directory run

~~~sh
set -o pipefail
python3 -B replay.py | diff - certificate.json
~~~

The program downloads six immutable inputs and checks their SHA-256 digests. For offline replay, pass `--pins DIRECTORY` with the files named in the script. The certificate expresses intervals as integer endpoints in units of $10^{-\text{decimal_places}}$. The finite height origin can be rechecked using the separately pinned verifier. [Dyadic data and verifier][heights] · [FLINT zero isolation documentation][flint]

[return]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/tree/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[count]: https://arxiv.org/abs/2107.06506v1
[landau]: https://github.com/the-omega-institute/trureturing-experiments/blob/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[flint]: https://github.com/flintlib/flint/blob/v3.6.0/doc/source/acb_dirichlet.rst#zeros-of-the-riemann-zeta-function
