# Period-four dominance and the depth-113 residual

At the full accepted depth-tail crossing for the fixed Pell seed, the R564 residual cannot contain a weak hit below depth 113. At depth 113 or greater it has two necessary preceding contexts. The admitted period-four profile also excludes every history ending in five copies of `132231` followed by the inherited suffix, regardless of the older rows. The comparison is at equal strength and terminal ratio throughout the inherited closed bracket and closed window $J^+$. It uses the fixed sheet-blind Bell squared score, one retention per history, seed $(2,1,1,-2)$ with inlet $(R,s^2,t,h)=(3/4,0,0,0)$, and native root tag 0. [R564 residual and its premises](../../sshx-r564-optimizer-and-scope.mNr5Pfpo/alternating-period-dominance/proof.md)

## Admitted profiles and a counterexample to the period-31 family

Use the even orientation and let $S$ be the inherited 74-row suffix starting `1322`. Write $U=	exttt{132231}$, $C=	exttt{231132231132231}$ and
$$
P_k=(31)^infty U^kS quad (kge0),qquad P_infty=U^infty S .
$$
Infinite repeats extend to the left. The period `31` fixes tag 0. The first $U$ sends 0 to 4 and $U$ then fixes 4. The suffix $S$ sends both 0 and 4 to 4. In the odd orientation exchange rows 1 and 2 and use connector `2` from the root to tag 2. The exchanged `31` fixes 2, the exchanged $U$ sends 2 to 10 and fixes 10, and the exchanged $S$ sends 2 and 10 to 10. The exchange preserves the ratio and squared score. These routes give nonempty exact-tag preimages for every finite suffix of all these profiles. The pinned steering theorem realizes the associated matched scores in the depth tail. [Pinned exact-tag steering and profile theorem](</tmp/ch39-8453-evidence/8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.md>)

The new profile is $W=(3231)^infty BS$, where $B=	exttt{13223113223113223113132231132},C$. Its period fixes tag 0 and $BS$ reaches 4. After the odd connector, the exchanged period `3132` fixes 2 and the exchanged ending reaches 10. The repeating portion has primitive period four.

The exact replay establishes the following strict bounds at each matched ratio in $J^+$ over the entire bracket.

| Compared score minus reference score | Bound |
| --- | --- |
| $P_k-P_9$ for $0le k<9$ | $<-10^{-145}$ |
| Any candidate ending in $U^{10}S$ minus $P_9$ | $<-6.8cdot10^{-152}$ |
| Any candidate ending in $V=	exttt{3113132231132},CS$ minus $P_9$ | $>1.83cdot10^{-114}$ |
| Any candidate ending in $U^5S$ minus $W$ | $<-1.85cdot10^{-114}$ |

Every $P_k$ with $kge10$ and $P_infty$ ends in $U^{10}S$. Thus $P_9$ is the strict pointwise maximum within this family. The ending of $W$ ends in $V$, so $W$ exceeds this maximum uniformly. There are also arbitrarily deep accepted rooted words of each orientation whose suffix lies in the $V$ cylinder and whose ratios lie in the interior of $J^+$. For even words apply fixed-strength root steering before $V$, which has length 102 and sends 0 to 4. For odd words apply it before `2` followed by the exchange of $V$, which reaches 10. The steering loops have even length and return to 0. Each of these rooted words beats every family member at its actual terminal ratio. This is a counterexample to dominance of the R564 residual by the entire specified family. [Exact certificate](comparison-receipt.json)

## Visit induction and the surviving contexts

For a shared row, let the exact two-point secant have ratio blocks $m,a$ and transverse blocks $b,D$. Pull the matched ratio relation and the difference of the transverse score backward by
$$
p=(p'D-a)/(m-p'b),qquad ell=ell'D+(ell'b)p .
$$
At the common terminal ratio set $p'=0$. The balance factor has the same value on both sides. Backward ratio bounds, forward invariant-chart enclosures and terminal matching enclose each intermediate secant. Every divisor has a strictly positive verified lower bound. The finite guides use 300 periods for each $P_k$ and 150 periods for $W$. The replay charges the inherited error $5(5/8)^m(17/40)^n$ for each finite guide replaced by an admitted profile, with $m,n$ its side and center row counts. For a comparison where the candidate's inlet is arbitrary, the interval already encloses every compatible inlet state. The same bound applies to a profile with this suffix by continuity. [Pinned pullback kernel](</tmp/ch39-8453-evidence/8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/tie-124/matched.py>)

At the crossing $Wle196/25$ by admission. The fourth bound in the table therefore excludes $U^5S$ uniformly. Its exclusion is absorbing under an older prepend. The extra rows preserve the inlet box at the fixed cut and terminal matching imposes the same restrictions there.

For the finer cut start at $CS$ and induct on prepend visits from the newest older row to the oldest. At each visit, extend each live context by all three rows. A negative score upper relative to $W$ discards the new context permanently, by the same absorbing argument. For a retained context, evaluate its exact rooted word from $(3/4,0,0,0)$, using outward arithmetic on the full bracket. Ratio disjointness rules out this rooted stop. A later stop with more prepends is still covered by the three outgoing choices. This induction covers the actual interval of possible cuts and every older prefix after a discard.

At every expanded depth from 90 to 112, every retained rooted ratio is disjoint from $J^+$. Combined with R564's entry conditions, this excludes depths 91 through 112 in the residual. After depth 112 the only live even contexts before $S$ are the following strings, each ending in $C$.

| Remaining even context before $S$ |
| --- |
| `13223113223113132231132` followed by $C$ |
| `23223113223113132231132` followed by $C$ |

The odd contexts exchange rows 1 and 2 before the exchanged $S$. At depth 113 or greater the two contexts are necessary for a weak hit. Finite endpoint attainment in them remains open.

## Reproduction

Run this from the assigned target with Python assertions enabled. The receipt includes the exact bounds, all prepend visits, the rooted ratio intervals and pinned input references.

```bash
set -o pipefail
/home/heca/.local/bin/python3.13 -IBS compare_profiles.py | cmp - comparison-receipt.json
```

[Replay source](compare_profiles.py) · [Exact receipt](comparison-receipt.json)
