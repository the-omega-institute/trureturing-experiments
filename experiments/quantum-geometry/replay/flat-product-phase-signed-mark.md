# Signed-mark coupling for the 279-query converse

The physical model has 16 persistent fixtures $f=(x,y,c,z)$ with class
$xycz$. The controller can choose any of 25 settings on fresh unfiltered
copies, see the full history of joint fine reports, and use an independent
random tape. The radius $r$ bounds the conditional joint half-$\ell^1$
distance from the Born row at the actual setting. Fix the tape and extend a
stopping controller to exactly 279 queries, freezing its decision and
continuing the experiment for the ignored queries.

Use the direct anchor at $s=52363/10^9$ and its uniform-prior risk floor
$L=900720068887219/18014398509481984$. Use the common decoder of
[the complete common-word converse](flat-product-phase-common-word.md).
Its source laws $P$ and $R$ at $s$ and $r$ have 277 donor floors $A=14/125$
followed by two donor floors $B=6/125$, with recipient floor $B$ throughout.
At parameter $t$ a step with donor floor $D$ has letter probabilities
$(D-t,B+t,1-D-B)$. The decoder keeps the anchor successor conditional on
the decoded group and the uniform split into the group's fine reports.
Thus each private-state report row at $r$ has TV at most $r$. This also
holds after averaging over compatible private states. For the same
uniform-prior conditional error $g$ on source words, $\mathbb E_P g\ge L$.

## Matching full transitions

Pair $f=(x,y,c,z)$ with $f^*=(x,y,c,-z)$ and use the same controller tape.
At each shared visible history the settings agree. Construct a subcoupling
on equal fine reports and attach the private successors conditional on the
respective report and source letter. Couple the remaining transition mass
to complete the original marginals. This construction works at each pair
of private histories, so each arm retains its original source and
trajectory law.

In the prefix the Born rows coincide except at setting $(3,4)$. The exact
anchor row at that setting is the single weakened ray, including at a
cap or after disclosure of the sign. The high and low groups swap under
the fixture flip. For $a=A-r$, $b=B+r$, and $n=1-A-B$, the matching
source-letter pairs $(D,R),(R,D),(N,N)$ have masses $b,b,n$.
The two cross pairs each carry a donor.

For the other live prefix settings use the anchor's full-TV high/low support
property. In each arm the donor and recipient displacement shapes $d,u$
are probability rows supported on groups of Born mass $A,B$, respectively.
The balanced shared routing and the full allocations preserve this
property, and splitting private successors at a cap or disclosure
preserves their grouped masses. On an idle setting the displacement is
zero. The exact replay checks the six grouped templates and all 18
ordered pairs with the same Born template.

On a high group match the same letter first. If $d_1\ge d_2$, the
remaining match is $DN$ with mass $a(d_1-d_2)$. On a low group,
if $u_1\ge u_2$, the remaining match is $RN$ with mass $B(u_1-u_2)$.
The reverse inequalities exchange the arms. Summing these groupwise
matches gives a single subprobability table in the order $D,R,N$,
where $\delta_d$ and $\delta_u$ are the half-$\ell^1$ distances between
the corresponding displacement shapes.

$$
\begin{pmatrix}
a(1-\delta_d)&0&a\delta_d\\
0&b(1-\delta_u)&B\delta_u\\
a\delta_d&B\delta_u&n-A\delta_d-B\delta_u
\end{pmatrix}
$$

The table has total mass $1-r(\delta_d+\delta_u)$ and is affine in the
two distances. Its four corners suffice for a continuation lower bound.
The idle row uses the corner with both distances zero.

At each of the last two steps the overlap in fine reports is at least
$\beta=1-8/125-2r$. Select exactly $\beta$ of common-report mass. Let
$c$ be its mass with two actual recipients. Each single-recipient mass
is at most $b-c$. Pad the two single-recipient flags from mass with no
recipient to obtain masses $\beta-2b+c,b-c,b-c,c$ on $NN,RN,NR,RR$.
The condition $\beta-2b+c\ge0$ supplies enough mass for this padding.
For a continuation lower bound it suffices to minimize over $c=0,b$.
The generic mode also uses this rule on non-$z$ prefix settings, with
$\beta=1-2r$. It retains the exact cross pairs at $(3,4)$ and avoids the
high/low support assumption on the other prefix settings.

## Integer replay and scope

Let $x_0=(A-s)/(A-r)$, $y_0=(B+s)/(B+r)$, and $\theta=x_0^{27}y_0^{19}$.
The score base $h$ rounds $1+(y_0-1)/7$ upward on a $10^{-40}$ grid.
The replay verifies $x_0h^3<1$, $h^7\ge y_0$, and that the terminal
donor likelihood factor is less than one. For each arm the prefix
increments for $D,R,N$ are $-3,+7,0$. At terminal steps an $R$ flag
adds $7$ and an $N$ flag adds zero. Clamp scores below $-42$ upward
and assign zero payoff on overflow above $70$. The retained partial
likelihood of each arm is bounded above by $h$ raised to its score.
Both marginal experiments continue after a discarded branch.

At depth 280 the payoff is $(\theta-h^{\max(0,i,j)})_+$. The backward
recursion minimizes the continuation across the applicable subcouplings
at each of the 279 depths, floor-rounding all values on the $10^{-80}$
grid. The replay checks nonnegativity and coordinatewise monotonicity.
On a completed common transcript the opposite classes and common
decision give exactly one error. The sum of the two negative-region
slack contributions there is at least the payoff. Averaging the arms and
fixture pairs gives the correction $\Gamma=F_1(0,0)/2$.

For $T=\{w:P(w)>\theta R(w)\}$ the resulting worst-fixture risk is at
least $(L-P(T)+\theta R(T)+\Gamma)/\theta$. The replay uses the strict
and tied integer tails from the published common-word replay and
rechecks its exact Born geometry and small-word crosscheck. The signed
correction is a separate bound on the same slack used by the older
complete-report coupling. Apply the two bounds individually.

The refined bound excludes cap 279 at **52.36218270265455 ppm**, with
risk excess over $1/20$ between $3.42450\cdot10^{-20}$ and
$3.42451\cdot10^{-20}$. The same bound is below $1/20$ at
52.36218270265454 ppm. Generic mode excludes cap 279 at
52.36218270265464 ppm. Inclusion of TV balls extends the exclusion
upward. With the existing policy results, the minimum cap is 279 on
$[0,49.23797569]$ ppm and 280 on $[52.36218270265455,104.49]$ ppm.
The intervening interval remains open in this analysis.

From the lab repository root, use Python 3.11 or later with assertions
enabled.

```sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-signed-mark.py
python3 -IBS experiments/quantum-geometry/replay/flat-product-phase-common-word.py
```

The first command defaults to the refined endpoint, the adjacent
negative probe and the generic endpoint. Arguments of the form
`ppm` or `ppm:generic` select exact rational probes. The second
command independently reproduces the predecessor's certificate.
