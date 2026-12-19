# Strong curvature and ratio optimization for Pell suffix profiles

Use the definite-sheet Pell seed, the 64 native addresses, positive pinching
followed by normalized squaring, and the fixed sheet-blind Bell readout.
Fix one common retention \(c=1-\eta\) in the closed interval
\([16257/20000,203233/250000]\). An itinerary at accepting tag
\(a\in\{0,2,4,10\}\) is admissible when every finite chronological suffix
has a nonempty reverse preimage of \(\{a\}\). The all-tags theorem realizes
its profile at each positive terminal ratio \(R=v/u\), in both the
fixed-retention and joint depth tails. [Signed rectangle and matched guides
from #3769](ch39-folded-pell-fixed-retention.md) · [All-tags profiles from
#3772](ch39-folded-pell-all-tags-closure.md#suffix-profiles-and-a-finite-depth-score-envelope)

For each such profile put \(x=\log R\), \(H=L^2\) and \(f(x)=\log H\).
The transverse profile is \(C^{1,1}\). Almost everywhere on
\([\log(1/2),\log 2]\), \(-3/4\le f''\le-1/50\). On
\([\log(3/4),\log(4/3)]\) the upper bound improves to \(-3/10\).
The global maximum occurs at the unique stationary ratio in \((1/2,2)\).
For each itinerary ending in \(132\) or \(231\), the maximizing ratio
belongs to \((1.00125,1.00193)\) and \(H(1.00125)>H(1)\), with both
scores evaluated on that profile at the fixed \(c\). Every profile whose
maximum reaches \(196/25\) has one of those suffixes.

## Derivative invariant for finite guides

Write \(z=(s,t,h)\), \(\mathcal D=[-1/4,1/4]\times[0,137/10000]\times[-137/10000,137/10000]\),
\(P=R^2/(1+R^2)\) and \(e=(1-c)/(1+c)\).
On a side row with \(\sigma=1\) for row 1 and \(\sigma=-1\) for row 2,
\[
(a,d,j,g)=\left(\frac{1-e}{1+et},\frac{1+\sigma eh}{1+et},
                \frac{e+t}{1+et},\frac{e+\sigma h}{1+\sigma eh}\right).
\]
For row 3 the coefficients are \((1,c,t,h)\). With \(Y=(1-s^2)Pd^2\)
and \(Z=(1-s^2)(a^2+P(d^2-a^2))\), the output transverse state is
\[
\widetilde z=\left(\frac{2}{1+Z}-1,\frac{j^2+g^2Y}{1+Z},\sigma jg\right),
\]
with sign \(+1\) in the last coordinate for row 3. The new log ratio
is \(y=x+\log c\) on row 3 and
\(y=x+\log(1+\sigma e h)-\log(1-e)\) on a side row.

Use \(P_x=2P(1-P)\), \(P_{xx}=4P(1-P)(1-2P)\) and the chain rule
\[
\widetilde z_y=\frac{\widetilde z_x}{A},\qquad
\widetilde z_{yy}=\frac{\widetilde z_{xx}-\widetilde z_x B/A}{A^2},
\]
where \(A=y_x>0\) and \(B=y_{xx}\). On a side row,
\(A=1+\sigma e h_x/(1+\sigma e h)\) and
\(B=\sigma e h_{xx}/(1+\sigma e h)-[\sigma e h_x/(1+\sigma e h)]^2\).
For row 3, \(A=1\) and \(B=0\).

The replay encloses the six input derivatives independently, with
coordinatewise absolute caps \((0.146,0.006,0.001)\) for the first
derivatives and \((0.22,0.010,0.0019)\) for the second derivatives.
It covers \([0,1]\) in \(P\) and \([-1/4,1/4]\) in \(s\) with
\(64\times20\) closed cells, using the full \(c,t,h\) and derivative
intervals in each cell. Elementary operations round outward to
multiples of \(10^{-16}\). Rows 1 and 3 preserve the caps and have
\(A>0\). Conjugation by \(h\mapsto-h\) exchanges the side rows and
commutes with row 3. It preserves the derivative boxes.
The bounded log increments and positive speed give a smooth increasing
bijection of the real log-ratio line at each step. The pure inlet
\(z=0\) starts with zero derivatives and each row preserves \(\mathcal D\),
so the caps hold through all finite guides. In particular the last
row gives \((|s'|,|s''|,|t'|,|t''|)\le(0.145,0.192,0.00471,0.00666)\),
where primes use the current log-ratio coordinate.

## Score curvature and passage to the profile

The accepted squared score is
\[
H(R,z)=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}.
\]
Thus
\[
f''=\frac{2R}{(1+R)^2}-\frac{4R^2}{(1+R^2)^2}
    -\frac{2(1+s^2)(s')^2}{(1-s^2)^2}-\frac{2ss''}{1-s^2}
    +\frac{2(t')^2}{(1+t)^2}-\frac{2t''}{1+t}.
\]
The first two terms together are at most
\(1/2-4r^2/(1+r^2)^2\) for \(R\in[r,1/r]\) with \(0<r\le1\).
On \([1/2,2]\) they are at least \(-5/9\).
For \(b=1/4\), the remaining terms have upper bound
\(U=2b(0.192)/(1-b^2)+2(0.00666+0.00471^2)\) and lower bound
\(-U-2(1+b^2)(0.145)^2/(1-b^2)^2\).
The resulting rational bounds imply the asserted curvature
for finite nonempty guides.

The \(m\)- and \(n\)-row matched guides of one itinerary differ in
each coordinate by at most \(\epsilon=((7/10)^m+(7/10)^n)/4\)
at every common terminal ratio, by the all-tags guide comparison.
For coordinate functions \(g_m,g_n\) and their common second
derivative cap \(K\), Taylor's integral formula gives
\[
|g_m'(x)-g_n'(x)|\le 2\epsilon/\delta+K\delta\qquad(\delta>0).
\]
Taking \(\delta=\sqrt{2\epsilon/K}\) makes the derivatives uniformly
Cauchy. Integrating them identifies the limit as the profile
derivative, which inherits the Lipschitz cap. The positive, smooth
score formula gives convergence of the log scores and their first
derivatives on compact \(x\)-intervals. Integrate the finite
curvature bounds between two points and pass to the limit in
the first derivative differences. The limit satisfies the same
curvature bounds almost everywhere.

The ratio factor in \(H\) is at most \(36/5\) for \(R\le1/2\) or
\(R\ge2\). At \(R=1\), \(H\ge(15/2)/(1+137/10000)^2>36/5\).
The global maximum is attained in the interior of \([1/2,2]\),
where strict concavity gives a unique stationary point. The
same argument applies to every finite nonempty pure guide.
If \(x_*\) is the maximizing log ratio, the lower curvature bound
gives \(0\le f(x_*)-f(x_0)\le(3/8)|x_*-x_0|^2\) for
\(e^{x_0}\in[1/2,2]\).

## Optimizer localization and threshold suffixes

For a rational terminal endpoint, bound the three inlet ratios
backward with the row multipliers on \(\mathcal D\). Subdivide the
first inlet in \(s\) and \(R\), propagate the transverse states and
derivatives through \(132\), and intersect each forward ratio box
with the corresponding backward bound. The replay encloses
\[
f'=\frac{2R}{1+R}-2P-\frac{2ss'}{1-s^2}-\frac{2t'}{1+t}.
\]
At \(R=1.00125\) the lower bound on \(f'\) is
\(55575690558/10^{16}>0\). At \(R=1.00193\) the upper bound is
\(-71181081025/10^{16}<0\). The \(h\)-sign conjugation transfers
the signs to \(231\). The bounds pass from the finite guides to
the profiles. Strict concavity gives the open optimizer bracket
and the strict score increase from \(R=1\) to \(R=1.00125\).

The disk bound confines any ratio scoring at least \(196/25\) to
\([3/4,4/3]\). The strict comparison on the compact wrong-suffix
class gives a score gap below \(14/5\), including when approximating
histories approach \(14/5\) from below. Since a profile can be
approximated with its own suffix and tag, threshold eligibility
requires \(132\) at tag 2 or 10, or \(231\) at tag 0 or 4.
[Strict terminal comparison in the closures](ch39-folded-pell-periodic-attainment.md#native-model-and-terminal-restriction-in-the-closures)

The result optimizes the ratio at fixed retention and itinerary.
Selecting a globally optimal itinerary, deciding whether the depth
tail reaches \(196/25\) at the critical strength, and deciding nonempty
finite attainment are open here. Physical instrument behavior requires
experimental evidence beyond this mathematical model.

## Replay

Run from the repository root with Python assertions enabled.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-profile-curvature.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-profile-curvature.py --refined
~~~

The refined run uses \(128\times40\) row cells and \(32\times16\)
terminal inlet cells. The base run uses \(16\times8\) terminal inlet
cells. Both runs execute the all-tags source replay, which calls
the signed-domain and contraction checks, and recompute the threshold
comparison and accepting routes from the repository sources.

The `--derivatives-only` flag emits the original R515 certificate
for either grid. Load the file with `runpy.run_path` to reuse the
derivatives. The callable `audit_grid` accepts grid sizes, inlet caps
and a retention interval. The callable `terminal_slope` accepts an
exact positive terminal ratio and a chronological tuple of row signs
from \((1,-1,0)\) for rows \(1,2,3\) respectively. Supply rational
strings or fractions for noninteger inputs. The returned endpoints
are integers scaled by \(10^{16}\).
