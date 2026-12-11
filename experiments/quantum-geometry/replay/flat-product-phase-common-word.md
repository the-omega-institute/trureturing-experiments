# Controller-uniform common-word converse at 279 paid queries

A fixture \(f=(x,y,c,z)\in\{-1,+1\}^4\) persists throughout each run, with
class \(xycz\). Queries use fresh unfiltered copies, 25 midpoint settings,
and full joint fine reports. The raw radius \(r\) bounds the conditional
half-\(\ell^1\) distance from the Born row given the fixture, visible
history, and chosen setting. A controller can hold an independent random tape.
For early stops, freeze its decision and pad to 279 at a fixed legal setting.

The direct anchor has uniform-prior error at least
\(L=900720068887219/18014398509481984\) at radius \(s=52363/10^9\).
Its donor floor is \(D=14/125\) at shots 1–277 and \(D=6/125\) at shots
278–279. Its recipient floor is \(B=6/125\) throughout. [Direct anchor](https://github.com/the-omega-institute/trureturing-experiments/pull/3081)

## Common simulation

At a fixed fixture, private history, depth, and setting, write \(p\) for the
Born group law and \(q_s\) for the anchor group law. Set
\(d=(p-q_s)_+/s\), \(u=(q_s-p)_+/s\), \(m=\sum d=\sum u\le 1\), and
\(C=(p-Dd-Bu)/(1-(D+B)m)\). The group floors ensure \(p-Dd-Bu\ge0\).
Decode donor, recipient, and neutral letters with group laws
\(d+(1-m)C\), \(u+(1-m)C\), and \(C\), respectively. Draw a fresh letter
with probabilities \(D-t,B+t,1-D-B\) at raw radius \(t\). The mixture is
\(p+(t/s)(q_s-p)\). Keep the anchor private update conditional on the
decoded group and then split uniformly into fine reports. Every anchor
group has positive probability. [Ternary decoder](https://github.com/the-omega-institute/trureturing-experiments/pull/3115)

The fine-row TV bound holds for each private state and remains valid
after averaging over compatible private states. Draw the entire source
word before the simulation. Its laws \(P\) at \(t=s\) and \(R\) at \(t=r\)
use the same decoder, controller, and tape. The conditional error
\(g(w)\) on a source word \(w\), averaged over the uniform fixture prior,
satisfies \(0\le g\le1\) and \(\mathbb E_Pg\ge L\).
The physical target error under this prior is \(\mathbb E_R g\).

## Matched fine reports

Pair each fixture \(f\) with \(f^*=(x,y,c,-z)\) and give both arms the
same tape. Their settings agree at each matched history. The opposite Born
fine rows are within \(8/125\) in TV, as verified over all 200 fixture-pair
and setting combinations. Matching reports have overlap at least
\(\beta=1-8/125-2r\) at any pair of private states. Scale the pointwise
minimum of the fine rows to a diagonal subprobability of mass \(\beta\).
In each arm use its conditional full transition given the matched report,
including its source letter and its private successor. This piece is
dominated by both full marginals. Couple the residual marginals to finish the
transition.

Each full row has recipient mass \(B+r\), so the diagonal piece with a
recipient in either arm has mass at most \(2(B+r)\). Thin its no-recipient
portion to mass \(\alpha=\beta-2(B+r)\) and mark it \(0\). Mark the rest
of the diagonal piece \(1\). These masses hold at every matched joint
history. The probability of matching all 279 reports with exactly \(j\)
marks \(1\) is \(m_j=\binom{279}{j}\alpha^{279-j}(2(B+r))^j\).
On this event each arm has at most \(j\) recipient letters. The decisions
agree while the true classes are opposite, so the error indicators sum to one.

## Likelihood slack and endpoint

Set \(x_0=(14/125-s)/(14/125-r)\), \(y_0=(B+s)/(B+r)\), and
\(\theta=x_0^{27}y_0^{19}\). The donor likelihood ratios are less than
one and \(y_0^7<\theta<y_0^8\) throughout the transition bracket.
This last inequality also follows from the logarithm bounds applied to
\(\delta=s-r\), \(h=14/125-s\), and \(l=B+s\).
The two sufficient rational conditions are \(12h>27l\) and
\(11(h+\delta)<27(l-\delta)\), the second checked at the largest \(\delta\).

On the matched events with \(j\le7\), both word likelihood ratios
\(\lambda(w)=P(w)/R(w)\) are at most \(y_0^j\).
The slack of the likelihood test on the region \(\lambda<\theta\)
contains the \(R\)-expectation of \((\theta-\lambda)g\).
In each arm the projected disjoint events are dominated by the target
trajectory law. Averaging both arms and then the pairs gives slack at least
\(\Gamma=\frac12\sum_{j=0}^7(\theta-y_0^j)m_j\).
For \(T=\{w:\lambda(w)>\theta\}\), the worst-fixture error is at least
\[
\frac{L-P(T)+\theta R(T)+\Gamma}{\theta}.
\]
The replay counts donor and recipient letters in the first 277 and final
two positions separately. It uses integer comparisons at the cutoff and
counts ties separately.

The prior endpoint in ppm is
\(r_+=52.3621827026549477341293601611934819559044445013573518336983010466568175858982184\).
At \(r_*=r_+-3249/10^{21}\) ppm, the bound exceeds \(1/20\) by between
\(5.08619\cdot10^{-27}\) and \(5.08620\cdot10^{-27}\).
At \(r_+-3250/10^{21}\) ppm the bound lies below \(1/20\).
Nesting of the allowed TV balls extends the physical exclusion from \(r_*\)
upward. The established 280-query policy gives minimum paid cap 280 from
\(r_*\) through 104.49 ppm. The interval above 49.23797569 ppm and below
\(r_*\) remains open.

Run `python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-common-word.py`
from the repository root. Decimal ppm arguments select exact rational probes.
The counting routine also checks itself against an exhaustive five-letter case.
