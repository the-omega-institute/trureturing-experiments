# Unbounded-depth Pell threshold crossings

In the fixed native Pell experiment, for every integer $k\ge3$, put
$n=106436036341250k$ and $m=200000000000000k$. Each of the two
chronological row words
$$
3^n1^m32132,\qquad 3^{n+1}2^m31231
$$
has a strict-excess component whose right endpoint is an exact crossing
of $14/5$ in $I=(0.18710108,0.18710108001)$. The respective depths are
$n+m+5$ and $n+m+6$. At an interior point of each component the
terminal ratio $R=v/u$ equals $1.0015566$ and the squared score exceeds
$196/25$ by at least $23918/10^{12}$.

Keep the definite-sheet preparation $(2,1,1,-2)$, all 64 native J.5
addresses and the fixed sheet-blind $B=ZZ+ZX+XZ-XX$ readout. Each history
uses a single $c=1-\eta$ for every beat. The native DFA starts in tag 0
and accepts at $\{0,2,4,10\}$. At the last-three-row inlet and the
terminal endpoint the tags are $14\to10$ and $9\to4$, respectively.
The two-step DFA loops certify this for every $k$ using the even
counts $n,m$. Acceptance supplies an address lift with positive Bell
pullback. Other score forms have magnitude at most 2.
[Native language and fixed measurement](ch39-folded-pell-native-language.md)

These crossings rule out a strict-sign suffix-panel cover of the
whole remaining comparison bracket beyond the sharper 75-beat candidate,
for either terminal suffix and after any finite depth cutoff.
The finite-word strict-excess supremum satisfies
$0.18710108<\eta_{\sup}\le0.1871196$.
Finite active attainment at $\eta_{\sup}$ and a strict-sign cover
restricted to a sufficiently small neighborhood of it remain open.
[Earlier finite crossing](ch39-folded-pell-critical-return.md#exclusion-at-the-global-critical-strength)
· [Uniform ceiling](ch39-folded-pell-threshold.md#revised-uniform-ceiling)

## Matched terminal slope

Use $z=(s,t,h)$ with $s=\sqrt{1-u^2-v^2}$ and $h=d/v$.
[Physical coordinate update](ch39-folded-pell-periodic-attainment.md)
The physical seed gives $(R,z)=(3/4,0)$. The auxiliary pure plus-block
guides start at $z=0$ with arbitrary positive $R$. Put
$P=R^2/(1+R^2)$, $e=(1-c)/(1+c)$ and $g_e(x)=(e+x)/(1+ex)$.
A side row has sign $\sigma=1$ for row 1 and $\sigma=-1$ for row 2.
Its factors are
$$
(A,D,J,G)=\left(\frac{1-e}{1+et},\frac{1+\sigma eh}{1+et},
                g_e(t),g_e(\sigma h)\right).
$$
Row 3 uses $(1,c,t,h)$. With
$Y=(1-s^2)PD^2$ and $Z=(1-s^2)((1-P)A^2+PD^2)$, the updates are
$$
R'=R D/A,\qquad s'=\frac{1-Z}{1+Z},\qquad t'=\frac{J^2+G^2Y}{1+Z},
\qquad h'=\sigma JG
$$
on the sides and $h'=JG$ on row 3. The mirror exchanges rows 1 and 2
and negates $h$. The squared score is
$$
L^2=4\frac{(1-s^2)(1+R)^2}{(1+t)^2(1+R^2)}.
$$

On the pinned retention band $[16257/20000,203233/250000]$, put
$M=137/10000$. For the physical orbits, $0\le Y\le Z\le1$.
The inequalities $g_{e_{\max}}(M)^2<M$, $2M^2<M$ and
$A,D\ge4/5$ preserve
$0\le s\le1/4,\ 0\le t\le M,\ |h|\le M$. In particular
$Z\ge(15/16)(4/5)^2=3/5$, which gives the bound on $s'$.
Differentiating the updates on this rectangle and all positive $R$
gives sup norm bounds $(\alpha,\beta,\beta_c)=(16/25,4/25,2)$
on the transverse derivatives with respect to $(z,\ell,c)$, where
$\ell=\log R$. The increment $\ell'-\ell$ has derivative bounds
$(\gamma,\gamma_c)=(11/100,5/4)$ in $(h,c)$. The replay checks the
rational majorants for these derivatives. In particular,
$|\partial_\ell P|\le1/2$, so $|\partial_\ell Z|$ is bounded by
half the largest possible $|D^2-A^2|$. The other bounds follow by
differentiating the axis scalings and Möbius factors and applying
the quotient rule to $s'$ and $t'$. The denominator $1+Z$ is at
least $8/5$ on every row and at least $1+(15/16)(89/100)^2$ on
the two side rows.

For two trajectories through the same $b$-row suffix at a common
terminal $R$, write $D_j=\|z_j-\bar z_j\|_\infty$.
Backward telescoping gives
$$
|\ell_j-\bar\ell_j|
\le\gamma\sum_{i=j}^{b-1}D_i+(b-j)\gamma_c|c-\bar c|.
$$
At common retention, bounding $q^{-j}D_j$ by its maximum for
$q=7/10$ gives an interior coefficient
$[\alpha+\beta\gamma/(1-q)]/q=524/525<1$.
Thus $D_b\le q^bD_0$. For different retentions, weight $D_j$ by
$w^{b-j}$ for $w=4/5$. The coefficient is now $91/100$.
The forcing is at most $3|c-\bar c|$, using
$a w^{a-1}\le\sum_{i=0}^{a-1}w^i\le5$ for integer $a\ge1$.
Two pure starts therefore have $D_b\le(100/3)|c-\bar c|$.
The fixed-$R$ score is 20-Lipschitz in $z$ for $L^2$, since
$4(1+R)^2/(1+R^2)\le8$ and the sum of the two remaining derivative
bounds is $2s+2\le5/2$.

For each retention, the pure start reaching the prescribed terminal
$R$ exists because its terminal log slope is continuous and differs
from its initial log slope by a bounded sum of increments. It is unique
because two pure starts with matched terminal slope have $D_0=0$,
then every $D_j=0$, and hence identical log slopes by backward
telescoping. A physical trajectory sharing that suffix and terminal
ratio differs in $L^2$ by at most $5(7/10)^b$.
The pure guide score at fixed terminal ratio is
$2000/3$-Lipschitz in retention.

For the 71-row suffix $1^{66}32132$, the outward rational replay
brackets the pure initial ratio between $0.0007583762649$ and
$0.0007583762651$ at the lower strength endpoint. At the matched
terminal ratio it gives a guide margin of at least $30634/10^{12}$.
The certified physical margin uses the unrounded guide bound minus
$(2000/3)10^{-11}$ and $5(7/10)^{71}$. Reflection gives the same
margin for $2^{66}31231$.

## Turning drift bounds into crossings

At $R=0$, extend the transverse row-1 map by $P=0$.
It maps the full rectangle into itself. Here $Z=(1-s^2)A^2\le1$
and $Y=0$, so the same bounds apply to $s',t',h'$. Its
$16/25$ contraction gives a fixed point $z_*(c)$. After 140
iterations from $z=0$, the distance to it is at most
$(16/25)^{140}/4$. Set $A_*(c)=(1+eh_*(c))/(1-e)$, the
row-1 slope multiplier at that fixed point. The mirrored row-2 map
has the same multiplier.

Let $\Delta(c)=\log A_*(c)+(n/m)\log c$. At the two strength
endpoints the enclosing intervals for $\Delta$, in units of
$10^{-16}$, are $[-2447,-2446]$ and $[2418,2419]$.
They follow from outward rational recurrence and a 32-term
atanh series with a geometric bound on its remainder. In
particular $m|\Delta(c)|>120$ at both endpoints for every $k\ge3$.

After the row-3 prefix, the two initial side-run slopes are
$R_0=(3/4)c^n$ and $R_0=(3/4)c^{n+1}$.
Each side row multiplies $R$ by a number in $[11/10,6/5]$.
Up to the first hit of $R\ge1$, inclusive, the actual log slope
after $j$ side rows differs from $\log R_0+j\log A_*(c)$ by
less than 4. Indeed, changing a transverse step from $R$ to 0
at common $z$ costs at most $2R^2$, from the formulas for
$s',t'$ and the independence of $h'$ from $R$.
The pre-hit squared slopes sum to at most
$1/[1-(10/11)^2]$. Summing the transverse errors geometrically
and multiplying by the log multiplier derivative gives the bound
$$
\frac{11}{100}\,
\frac{1/4+2/[1-(10/11)^2]}{1-16/25}<4.
$$
The estimate also applies if the finite side run stops before a hit.

At the lower strength endpoint the predicted log slope at step $m$
is below $-120$, and at each earlier step it is smaller still.
A first hit by $m$ contradicts the error bound. The side run ends
below $2^{-100}$ since $120-4>100\log 2$. At the upper strength
endpoint a failure to hit by $m-100$ gives a contradiction. The
predicted log slope there is greater than $120-1-20$, allowing
$\log((3/4)c)>-1$ and $\log A_*<1/5$ per omitted row.
There are at least 100 further side steps, each expanding by at
least $11/10$. Appending the five final rows gives $R<1/4$
at the lower strength endpoint and $R>4$ at the upper one.
The disk bound gives $L\le2(1+\min(R,1/R))<5/2$ at both.

All beat maps and the chosen Bell score are continuous in the
single shared retention. For each word the intermediate value
theorem gives a strength in $I$ with the exact terminal ratio pin.
The suffix margin there is strictly positive. The strict-excess
component through this point has an interior right endpoint with
$L=14/5$ by continuity and the strict upper-end deficit.
The inherited physical inlet bounds apply at each such crossing.
In particular $979/1000<R_{\rm in}<10009/10000$.
The row immediately before the final suffix is the opposite side
from its entry row. In the orientation of the last retained side
row, the state entering the final pinch has
$t>51667097/10^{12}$ and $d<-47620758/10^{12}$.
[Inlet bounds](ch39-folded-pell-threshold-inlet.md)
· [Signed floors](ch39-folded-pell-threshold.md)

## Exact replay and dependencies

Run from the experiments repository root with standard-library Python.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-unbounded-crossings.py
~~~

The program verifies the rational margins, slope drift, bracket order,
and native DFA paths. It reproduces the R505 certificate byte for byte.
The [pinned inputs](ch39-folded-pell-unbounded-crossings-inputs.json)
record the earlier period-study comparison and its source identities,
the R504 matched-terminal-slope constants, and the R505 word and
guide parameters. The [expected report](ch39-folded-pell-unbounded-crossings.json)
records the outward bounds. The interval recurrence uses a $10^{-48}$
outward grid and the logarithm series uses exact fractions.

The crossing proof uses the fixed Pell recurrence, the contraction
bounds and the native language theorem. The earlier finite crossing
and uniform ceiling locate the new interval in the remaining bracket.
The period-26 return search, scalar return exclusions, longer-period
analysis, and earlier witness search are independent of the new proof.
The inlet and signed-floor theorems apply to the physical equality
histories after the existence argument. The replay loads the native
DFA table and its acceptance set from the existing Python source.
The symbolic two-step loops give acceptance at every claimed depth.
