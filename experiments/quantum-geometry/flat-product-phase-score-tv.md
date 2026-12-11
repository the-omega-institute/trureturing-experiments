# Hard cap under conditional score TV near 52.8 ppm

The minimum hard cap is **279 paid copies** throughout the closed raw-TV
band **[52.793959796132, 52.8] ppm** when the observed conditional score
row is within \(6040203868/10^{18}\) in TV of the fixed balanced reference at
52.8 ppm. This applies to all three registered physical readout classes
and to arbitrary conditional joint readout with the same score
restriction. One controller achieves the upper bound uniformly over
fixtures and admissible causal laws. The unrestricted minimum at
52.8 ppm remains open in all four classes.

## Experiment and readout classes

The unknown fixture \(f=(x,y,c,z)\) is fixed across fresh independent
unfiltered preparations. The trace-one state is
\[
 \rho_f=\frac{1}{25}\left(I_{25}
       +\frac25\sum_e s_e J_e\otimes J_{e+1}\right),\qquad
 (s_{12},s_{03},s_{13},s_{02},s_{23},s_{01})=(x,y,xc,yc,c,z).
\]
Here \(J_{ij}=e_i e_j^\top-e_j e_i^\top\), and \(e+1\) shifts
both endpoints by one. The class sign \(xycz\) is positive for NPT.
Each wing measures one of the five midpoint PVMs and returns one of
five ports. At setting \(a\), let \(G_a\) send the recorded port pair
to its hit edge and sign \(-uv\) from the two signed ports, or to a
neutral label. The active settings in edge order are
\((4,0),(4,0),(2,3),(1,2),(0,1),(3,4)\). Each rectangle has two
agreeing and two disagreeing fine cells of masses \(7/125\) and \(3/125\),
respectively. All other fine cells have mass \(1/25\). The two shared
rectangles use disjoint signed pairs on each wing.

Let \(P_f^a\) be the nominal raw row and \(Q_f^a(\cdot\mid h)\) the
recorded row conditional on the true fixture, chosen setting and full
accessible pre-shot history \(h\), including all pre-shot disclosures.
Average hidden randomness under its conditional posterior given this
information. The raw bound is
\(\mathrm{TV}(Q_f^a(\cdot\mid h),P_f^a)\le\epsilon\) for each such
conditioning, with TV equal to half the \(\ell_1\) distance.

- Stationary independent local product readout applies
  \(A_i(u\mid r)B_j(v\mid s)\) to nominal ports \(r,s\) at settings
  \(i,j\). Each kernel uses its wing's local setting and port, and
  uses independent fresh private draws.
- Separated local-setting readout with hidden fresh shared randomness
  draws a common branch independently of the current nominal ports
  and past. Within each branch the kernels act separately as above.
  The branch is hidden when checking the recorded row.
- Calibrated separated persistent memory permits state and correlated
  hidden randomness persisting across shots. Each wing uses only its
  permitted local information and its local setting and port, without
  access to the remote setting or port through communication. The
  conditional row averages the hidden state with its posterior
  weights, including the information in the choice of setting.
- Arbitrary conditional joint readout allows a causal raw row for
  each fixture, setting and accessible history subject to the bounds.

The controller is chosen before the unknown fixture and law. Its loss
is the unconditional wrong-class probability, required to be strictly
below \(1/20\) for every fixture and admissible law.

## Physical reference and band endpoints

Put \(D=33/625000\) and \(\tau=6040203868/10^{18}\). For a live setting with
\(k\) rectangles, the balanced reference \(B_f^a\) uses Alice-only
symmetric sign swaps with probability \(125D/(8k)\) on each relevant
local signed pair, with Bob's kernel the identity. Alice uses \(k=2\)
at local setting 4 and \(k=1\) at the other local settings. The swaps
also act at idle setting pairs sharing that local setting, where the
nominal uniform row is invariant under these doubly stochastic
kernels. The extra premise at every \(f,a,h\) is
\[
 \operatorname{TV}\big((G_a)_*Q_f^a(\cdot\mid h),(G_a)_*B_f^a\big)
 \le \tau .
\]
The map \(G_a\) records the score label before censoring capped scores.

In a live rectangle, an odd sign swap with probability \(r_e\) moves
\(d_e=8r_e/125\) of total mass from agreement to disagreement. Each
agreeing fine cell loses \(d_e/2\), and each disagreeing cell gains
\(d_e/2\). The rectangles are disjoint, so the raw TV from nominal is
\(\sum_e d_e\), and the score TV from the balanced reference is
\(\sum_e |d_e-D/k|\). The two quantities are zero on idle rows for
these kernels. For any \(\epsilon\in[D-\tau,D]\), take
\(d_e=\epsilon/k\) on live rectangles. This gives raw TV \(\epsilon\)
and score TV \(D-\epsilon\). In particular the law at
\(D-\tau=13198489949033/250000000000000000\) saturates both bounds, and the law at \(D\)
coincides with the reference. Both are implemented by the same
Alice-local construction with the corresponding swap rates.

At raw radius \(D\), the shared doses \(D/2+\tau/2,D/2-\tau/2\), and
singleton dose \(D\), give an asymmetric stationary independent product.
A second stationary branch interchanges the two shared doses. A hidden
fresh common branch or one sampled once and kept as persistent state
can select either realization. For any posterior branch weights, the
mixture obeys both TV bounds by convexity. A stationary product
assigning the entire shared dose to one rectangle has raw TV \(D\)
and score TV \(D>\tau\), which witnesses strict inclusion in the broad
calibrated classes.

## Fixed policy and uniform upper bound

Use the six scores in order \((x,y,xc,yc,c,z)\) with caps
\((12,12,12,12,4,13)\). An uncapped hit adds its recorded sign
\(-uv\). Either cap absorbs a score, and hits on that score then
produce stays. The surrogate transfers 26.404 ppm per shared
rectangle and 52.808 ppm per singleton. The policy uses the existing
exact surrogate posterior, floors predictive hit weights on
\(2^{30}\), assigns residual weight to stay and floors the largest
nonnegative reliability improvement. Ties use the order shared,
\(xc\), \(yc\), idle \((0,0)\), \(c\), \(z\). Its action key sorts the
two magnitude pairs, quotients the first five signs by the fixture
gauge on their nonzero support and uses the magnitude of \(z\).
It restores the companion action on strict pair reversal. The
terminal decision is the exact surrogate posterior class sign with
an independent fair coin at zero. All 279 shots are paid.

Orienting scores by the true edge signs preserves the action key
and multiplies the vote and true class by the same character. Thus
the balanced evaluation applies to every fixture. The pinned native
interval is \([49999932342,49999932621]/10^{12}\). Its recursion
ceilings each loss update on the \(10^{12}\) grid, and the normalized
row expectation is nonexpansive in sup norm. Therefore the cumulative
upward error is at most 279 grid units.

Fix the fixture and let \(P,Q\) be the reference and actual laws on
the successive censored score observations. On a given score
transcript the setting is fixed by the policy. Averaging the actual
rows over compatible full accessible histories preserves the TV
bound by convexity, and merging frozen hits into stay preserves it
by contraction under \(G_a\) followed by censoring. Every possible
censored successor is in the reference row's support. Its masses
are \(14/125-D/k\) and \(6/125+D/k\) for each retained rectangle,
with the stay mass at least \(17/25\). A frozen rectangle keeps its
original dose in the raw law, with both its score outcomes merged
into stay. Thus every positive reference mass is at least \(m=6/125\).

For the conditional successor rows \(p,q\), the positive and negative
parts of \(q-p\) each have mass at most \(\tau\), so
\[
 \sum_j p_j(q_j/p_j-1)^2
 \;\le\; \frac{\sum_j(q_j-p_j)^2}{m}
 \;\le\; c_*=\frac{2\tau^2}{m}
\]
on the reference support. The terminal coin adds no likelihood factor.
For the transcript likelihood \(L=dQ/dP\), iterate conditional second
moments to obtain \(E_P L^2\le(1+c_*)^{279}\le1/(1-279c_*)\).
The last inequality follows by bounding
\(\binom{279}{j}\le279^j\) and summing the geometric series.
Since \(E_PL=1\), Cauchy–Schwarz applied to the centered error
indicator, with \(u=49999932621/10^{12}<1/2\), gives
\[
 Q(\mathrm{error})\le
 u+\sqrt{u(1-u)\,\frac{279c_*}{1-279c_*}}.
\]
Exact rational squaring bounds this strictly below
\(49999999992/10^{12}\), giving a margin greater than \(8/10^{12}\)
from \(1/20\).

### Extending the score-TV band by the likelihood distribution

The second-moment estimate above uses score TV at most \(2867/10^{12}\).
For the wider band, write \(T\) for the score TV bound and \(m=60033/1250000\)
for the minimum positive reference successor mass over the fixtures,
settings and cap projections. Censoring capped scores is a deterministic
map and can only decrease TV. All successor entries allowed by the
score map have positive reference mass.

Conditional on the current history, the row likelihood \(q_i/p_i\) has
mean one. It lies in \([1-a,1+a]\) for \(a=T/m\). The mean positive and
negative deviations both equal the row TV and are at most \(T\). The
secant bounds for a convex function on each side of one therefore give
a convex-order upper bound by a variable \(Z\) with values \(1+a,1-a,1\)
and respective probabilities \(m,m,1-2m\). Applying this inequality
successively conditional on the history bounds every convex function
of the transcript likelihood by the corresponding expectation for a
product of 279 independent copies of \(Z\). A terminal coin with the
same conditional distribution under both laws carries likelihood one.

For a reference error event of probability at most \(u=49999932621/10^{12}\)
and \(k\ge0\), use
\[
 Q(\mathrm{error})\le ku+E[(\textstyle\prod_{j=1}^{279}Z_j-k)_+] .
\]
Take the cutoff at the reference mass \(u\). For the two tested positive
\(T\) values, sorting count triples by decreasing \(i-j\), then increasing
\(j\), exactly sorts their likelihoods \((1+a)^i(1-a)^j\). The order
follows from \((1+a)(1-a^2)^{279}>1\). The strict upper tail has 18,499
count triples and the cutoff triple is \((11,3,265)\). The reference
tail mass lies strictly below \(u\) and including the cutoff mass
exceeds \(u\). The replay sums these multinomial masses exactly and
fills the remaining reference mass at the cutoff likelihood.

At \(T=6040203868/10^{18}\) this upper bound lies below
\(499999999999999917099/10^{22}<1/20\). The adjacent grid value
\(6040203869/10^{18}\) moves this comparison above \(1/20\).
That comparison concerns an upper envelope of abstract likelihood rows.
The fixed controller's exact failure point under the score restriction
remains open.

## Full-record lower bound and unrestricted status

The nominal uniform-prior lower bound at 278 copies is
\(2276575517214829069/45515100937101770752>1/20\) for every full-label
causal controller, including private seeds, randomized decisions,
optional stopping and all 25 settings. Paid idle padding covers
smaller caps. Worst-fixture risk dominates the prior average.

For each \(\epsilon\) in the band, give the controller full knowledge
of the admissible balanced product law at radius \(\epsilon\).
A nominal full-label controller can simulate it by applying the known
Alice-local swap to the nominal port on each selected shot before
feeding the resulting pair to the simulated controller. Start with
the same fixture-independent private seed. Conditional on each
simulated history, the fresh nominal copy and fresh swap give exactly
the selected law's next row, so induction preserves the complete
transcript, stopping time and decision law for every fixture. Each
simulated shot costs one nominal copy. This transfers the nominal
converse to a law in every restricted class, including at both
endpoints. Together with the upper bound it gives the stated
minimum of 279.

With only the generic raw-TV calibration at \(D\), the same controller
has arbitrary conditional joint-TV risk in
\([50030179555,50030179834]/10^{12}\). For a fixed fixture and every
policy state with shots remaining, take a nominal fine label with
minimum continuation loss and one with maximum continuation loss.
If the spread is positive, transfer \(D\) from the former to the
latter. The fine masses lie in \([3/125,7/125]\), so both cells allow
the transfer. A zero spread needs no transfer. This causal law
attains the row supremum by backward induction, since any signed
mass perturbation of TV at most \(D\) increases expectation by at
most \(D\) times the spread. The same \(279\)-unit rounding bound
applies to the attained worst-case root.

Two further fixed-policy comparisons use abstract causal dose envelopes.
Writing \(\Delta_e=V_e^- - V_e^+\) for each uncapped rectangle's
continuation-loss difference, a dose change adds \(\sum_e d_e\Delta_e\)
to the nominal row. Doses \(0\le d_e\le D/k\) with a common dose
within the setting maximize this increment at
\((D/k)(\sum_e\Delta_e)_+\). Separate doses maximize it at
\((D/k)\sum_e(\Delta_e)_+\). Here \(k\) is always the number of
physical rectangles before censoring. The respective risk intervals
are \([50005085991,50005086270]/10^{12}\) and
\([50005388684,50005388963]/10^{12}\). The envelope may select a
different dose at every history. These conclusions concern the
fixed policy and the specified envelopes. Physical realizability of
the maximizing laws under separated memory depends on the information
available to the wings.

The retained unrestricted results give minimum 279 on
\([0,49.223906146]\) ppm and minimum 280 on \([52.80912573,104.49]\) ppm
in all four classes. The unrestricted minimum within the intervening
open interval, including at 52.8 ppm, can be 279 or 280 based on
these bounds. The separate neutral-port reset results give minimum 279 through
132.2211 ppm for correlated either-wing resets and 215.4603 ppm
for a fixed designated wing under their respective reset hypotheses. [Phase hard-cap experiment](flat-product-phase-adaptive-hard-cap.md)

## Replay

The replay checks the pinned 52.8 ppm output and original exits,
the nominal lower-bound arithmetic, all 400 fixture-setting rows
and 512 capped projections, and both exact rational risk bounds.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-score-tv.py
~~~

For native regeneration, build the pre-existing evaluator from
phase experiment commit `2f3599664153acd2073543a68655980d83a0e83e`
with SHA-256
`9b79f1b6aabb0969ae069a204b532c664be91bfaf8c9edd8d791227643707b90`.
The earlier R107 receipt used commit
`318b1d2c705837a4048b63f78bc3e55bc36ab5b0`, whose serial evaluator has
SHA-256 `9f481245cade5216fd3c025c45fdfeb20aa1446d4f9903e38fc1e2a397a763f3`.
Its applied OpenMP evaluator matches the pinned #2962 evaluator
byte for byte. The row and nominal reconstruction sources match
across the two commits. This uses GCC, OpenMP and
64-bit OpenSSL. The native recurrence takes roughly 3 GiB RAM.

~~~sh
(
  set -eu
  replay=experiments/quantum-geometry/replay
  out=$(mktemp -d)
  trap 'rm -rf -- "$out"' EXIT
  phase_base=2f3599664153acd2073543a68655980d83a0e83e
  GIT_NO_LAZY_FETCH=1 GIT_ALLOW_PROTOCOL= git -c maintenance.auto=false -c gc.auto=0 \
    show "$phase_base:$replay/flat-product-phase-observable-policy.cpp" > "$out/policy.cpp"
  test "$(sha256sum "$out/policy.cpp" | cut -d ' ' -f 1)" = \
    9b79f1b6aabb0969ae069a204b532c664be91bfaf8c9edd8d791227643707b90
  g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror \
    -ffp-contract=off "$out/policy.cpp" -lcrypto -o "$out/policy"
  rc=0
  env LC_ALL=C OMP_DYNAMIC=FALSE OMP_NUM_THREADS=4 \
    "$out/policy" 12 12 4 13 52808 52808 b52800 52800 \
    > "$out/native.txt" 2> "$out/native.err" || rc=$?
  printf '%s\n' "$rc" > "$out/native.exit"
  rc=0
  node --max-old-space-size=512 "$replay/flat-product-phase-censored-bellman.js" \
    14 14 14 14 278 > "$out/nominal.jsonl" 2> "$out/nominal.err" || rc=$?
  printf '%s\n' "$rc" > "$out/nominal.exit"
  test ! -s "$out/native.err" && test ! -s "$out/nominal.err"
  python3 -B "$replay/flat-product-phase-score-tv.py" \
    --native-capture "$out/native.txt" --native-exit "$out/native.exit" \
    --nominal-capture "$out/nominal.jsonl" --nominal-exit "$out/nominal.exit"
)
~~~
