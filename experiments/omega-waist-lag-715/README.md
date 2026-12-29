# No length-1458 binary replay through lag 715

A cyclic binary word of length $1458$ cannot realize the mismatch fractions $2(14\min(j,1)+2\min(j,7))/729$ at every lag $0\le j\le715$. The observations force an ordered near-pair count of 556 on the folded circle. The rank inequalities and integer searches below exclude each possible maximum mass in a fourteen-site window. The shortest remaining period is therefore at least $2187$, since the first lag requires a multiple of $729$ and the original observation window already excludes length $729$. [Earlier period exclusions through lags 363 and 716](https://github.com/the-omega-institute/trureturing-books/pull/11880)

## Reproduce the exclusion

Run from this directory with Rust 1.95 or later. Everything is evaluated with integer arithmetic. The binaries may be removed after the checks finish.

```sh
scratch=$(mktemp -d)
for unit in separated-pairs anchor-bound mass-nine-ranks; do
  rustc --edition=2024 -O -C overflow-checks=yes "${unit}.rs" \
    -o "$scratch/$unit" || exit
done
"$scratch/separated-pairs" --anchor-census
"$scratch/separated-pairs"
"$scratch/separated-pairs" --lifted
"$scratch/separated-pairs" --mass-eleven-pairs
"$scratch/anchor-bound" --mass-eight-triples
"$scratch/anchor-bound" --mass-eight-pairs
"$scratch/anchor-bound" --mass-nine-eight-scores
"$scratch/mass-nine-ranks"
"$scratch/anchor-bound" --mass-ten-eight-scores
"$scratch/anchor-bound" --mass-ten-cap-seven
"$scratch/anchor-bound" --mass-eleven-triples
"$scratch/anchor-bound" --mass-eleven-cap-seven
"$scratch/anchor-bound" 12
"$scratch/anchor-bound" 13
"$scratch/anchor-bound" 14
"$scratch/anchor-bound" 15
"$scratch/anchor-bound" 16
```

The separated pair searches reject every separated $(11,9)$, $(13,7)$, $(14,7)$ and $(15,6)$ pair in the folded test and every $(12,7)$ and $(16,5)$ pair in the joint layer test. The mass-eleven search splits according to whether the exterior attains eight. In the attained case it gives 502. In the cap-seven case it tests 70,759 compact anchors and 615,076,659 forty-site blocks. Of the blocks reaching the initial threshold, 3,461,717 admit a binary lift. The extreme-start cover closes the last 49 cases with a maximum of 553. There are no survivors. For masses twelve through sixteen the counts are as follows.

| Maximum mass | Compact anchors | Forty-site blocks | Initial bound at least 556 | Blocks admitting a lift among these | Final survivors | Greatest final bound |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 67,141 | 269,110,920 | 36,792,676 | 11,533,244 | 0 | 555 |
| 13 | 46,318 | 92,014,163 | 37,493,050 | 12,126,512 | 0 | 555 |
| 14 | 21,972 | 23,159,865 | 16,307,773 | 6,146,695 | 0 | 555 |
| 15 | 6,301 | 3,780,660 | 916,029 | 162,822 | 0 | 555 |
| 16 | 875 | 319,770 | 12,018 | 92 | 0 | 555 |

The following commands replay selected intervals. The two mass-eight intervals include both orders of the exceptional pair described below.

```sh
"$scratch/anchor-bound" --mass-eight-pairs 9700 9601
"$scratch/anchor-bound" --mass-eight-pairs 14240 14240
"$scratch/anchor-bound" --mass-nine-cap-seven 5020 5000
"$scratch/anchor-bound" --mass-nine-cap-seven 5520 5501
"$scratch/anchor-bound" --mass-nine-cap-seven 8900 8800
"$scratch/anchor-bound" --mass-ten-cap-seven 46020 46001
```

The arguments are `END START`, both inclusive and one-based. Omitting the range scans the complete census of 19,883, 37,104, or 57,516 first anchors, respectively. The verifier reports any case it cannot bound below 556 and fails if one remains. A successful interval certifies only its indicated range.

The two-cut replay on anchors 9601–9700 checks 14,167 shape pairs and 65,388 joint lifts. The single-anchor replay at 14,240 checks 434 pairs and 5,038 lifts. Both have no survivors and a maximum bound of 555. The other interval results appear with the cap-seven search below.

## Folded constraints

Let $A(d)=\sum_i x_i x_{i+d}$ be the oriented cyclic overlap of the original binary word and $w$ its weight. Complement the word if necessary so $w\le729$. At a nonzero observed lag, half the mismatch count is $28+4\min(d,7)$, so the plateau gives $w\ge56$. Write $w=56+c$. The total of the observed half-counts, including their reflected lags, is 79,912. Summing the unknown 27 terms gives $w(1458-w)-79912$. Each is between zero and $w$. After subtracting $27\cdot56$, this gives

$$
-1512\le c(1346-c)-2912\le27c.
$$

The lower bound excludes $c=0,1$. The polynomial $c(1319-c)-2912$ is concave and positive at both ends of $[3,673]$, so the upper bound excludes that interval. Thus $w=58$. The folded count at displacement $d$ is $F(d)=A(d)+A(729-d)$. For $14\le d\le715$ both terms equal two. Subtracting all 702 oriented long counts from $58^2$ gives $K=556$ for the ordered count at distances up to thirteen.

Use consecutive indices when assigning a folded interval to the two binary layers. At a fixed alignment between separated blocks, same- and opposite-layer counts spend the two budgets $A(d)$ and $A(729-d)$, each at most two. Exchanging both layers in one block interchanges these cross tests. Within a block the short same-layer budget is $A(d)=30-4\min(d,7)$. Sites of occupancy $u,v$ force $(u+v-2)_+$ in both layer relations before counting pairs between two singletons. At a long lag with folded count four, the opposite-layer count is two. This gives the parity equation used in the search, with integer same- and opposite-layer budgets still checked after the assignments.

For two fourteen-site windows with thirteen or more intervening sites in each direction, all 27 cross coefficients use long lags. Their sum is the product of the masses. In `separated-pairs.rs`, at depth $r$ the outside-in assignment has determined $2r$ coefficients, and the sum of the rest is at most $4(27-2r)$. At every depth check the completed coefficients, the corresponding internal short-lag forced overlaps, and the remaining mass capacity. At depth seven check the middle thirteen coefficients and the remaining short-lag overlaps. For $(12,7)$ and $(16,5)$ also check the joint binary assignments. The folded $(13,7)$ check visits 85,844 complete candidates and finds none compatible. The folded $(14,7)$ check visits 26 complete candidates and finds none compatible. The folded $(15,6)$ check visits 25,780 complete candidates and finds none compatible. The joint $(12,7)$ check visits 12,156,506 complete candidates and finds none compatible. The joint $(16,5)$ check visits 261,008 complete candidates and finds none compatible. Deleting copies can only decrease the tested counts. The corresponding separated caps are six for mass twelve through fourteen, five for mass fifteen, and four for mass sixteen.

## Counting the exterior

The local census runs over every nonempty occupied mask on fourteen sites and every doubled submask. At each short lag it rejects a sum of forced overlaps above the binary budget. The empty mask has mass zero. For a nonempty word, reflection preserves these tests and the mass, so counting one representative per reflection orbit suffices. Of the $3^{14}$ ternary words, no word with mass above sixteen passes. At mass sixteen there are 1,612 reflection representatives. The compact census then uses only words with the first site occupied, reflecting on the occupied span. The only compact representative of mass eight through sixteen that passes the forced tests but lacks a binary lift has mass thirteen and masks $(13003,8842)$. Its singleton sites $0,6,12$ would have to be pairwise in different layers since the forced contributions exhaust the budgets at lags six and twelve. The enumerator retains this representative until the full lift test.

Slide a maximum window to its first occupied site. It loses no copies and gains none by maximality. Reflect and slide if necessary to select the smaller pair of masks of the occupied span in the two orientations. Enumerate the thirteen sites at each end of this anchor and recheck the joined forty-site block. The exterior is a line for distances at most 26 because the other route crosses forty sites. Every exterior fourteen-site window is separated from the anchor. Write $M$ for the anchor mass and $h$ for the exterior cap, initially eight for $M=11$, six for $M=12,13,14$, five for $M=15$, and four for $M=16$.

Let $N$ be the exterior mass and $K_B$ the fixed block's ordered near count. At an exterior copy $i$, let $q_i$ count its exterior neighborhood of radius thirteen, $r_i$ be the maximum mass in its intervals of at most fourteen sites, and $t_i$ count the neighborhood's pairs at distances 14–26. An interval missing the center lies to one side and has its far endpoint within thirteen sites of the center. Extend it within the exterior line to a fourteen-site window containing the center. With $e=q_i-r_i$, rank gaps at least $r_i$ produce $t_i\ge e(e+1)/2$. At integer slope $s$ the excess over $s e-\binom{s}{2}$ is at least $(e-s)(e-s+1)/2$. The first three copies at either end satisfy $e\le0,1,2$ respectively by taking the inward half-window. These triples are disjoint because a forty-site block of mass $M+e'$ requires $e'(e'+1)/2\le4(40-14)$, leaving $N\ge29$. At slopes $1,2,3,4$ the two ends save $0,2,8,20$.

For a pair at distance $d$ in $[14,26]$, its exterior centers and one endpoint fit in fourteen sites, so each unit of folded pair weight has at most $a_d=\min(h-1,2(27-d))$ exterior centers. Subtract the fixed block's count $F_B(d)$ from four to obtain the residual budget. Deduct mixed pairs at that same coefficient. A copy in an exterior end strip contributes twice its near block interaction to $K$. The code maximizes each end's slope score. It uses caps from individual sites in the first bound and complete block-plus-strip lifts in the mass-sixteen refinement. Independent maxima for the two strips relax the joint constraints.

The short-leg refinement can replace a distance's center charge by $27-d$ possible sites per pair unit plus the allowance for doubled centers. An extra copy at a doubled center uses both short-leg budgets. For unequal leg lengths $p,q$ the two charged edges identify the center, so the additional weight is bounded by the product of the remaining budgets. At a repeated edge the two centers are doubled, exhausting that edge's lag budget and forcing the two other endpoints to be single. The weight is at most four, which again fits the product bound. An equal-leg doubled midpoint consumes both units of its length, with single endpoints and at most one additional unit of weight. If this midpoint occurs, an unequal leg type sharing its length can only use this same center, with extra weight at most the other leg budget. Otherwise the allowance of one for the midpoint is unused. The shared calculation subtracts at most one for each such midpoint allowance. If two savings are charged to one unequal type, both short budgets were two and the allowance of four drops by at least two. For a separately charged distance the mixed-pair deduction is omitted. These estimates give

$$
sK\le s\left(K_B+\sum_i r_i\right)+\binom{s}{2}N
  +\text{center budget}+\text{end scores}-\text{end slack}.
$$

Take the smallest bound over the four slopes, dividing the numerator by the slope and rounding down. The search retains equality at 556.

## Testing exterior shapes

For maximum mass eleven through fifteen, enumerate the compact shapes of exterior windows of the tested mass. Each shape begins at its first occupied site, keeps its original orientation, and fits in fourteen sites. Use one lift of the forty-site block and one lift of the shape. The sum of their internal same-layer counts at each short lag must fit the one budget at that lag. The central anchor and the shape are separated, so the two binary cross counts must each be at most two at every alignment.

If the shape has at least thirteen intervening sites from the forty-site block in both directions, apply the same separated cross test to the whole block. Otherwise unwrap the arc at the close end. In both orders, place the shape and the forty-site block with a gap of $0,\ldots,12$ sites between them. Try both relative exchanges of the shape's layers. On the union, test all positive same-layer counts and both long-lag channels. Its length is at most 66. The union includes every known pair for that placement and omits other pairs, so a budget failure excludes the placement. Every actual window of the tested mass therefore gives a shape retained by this test.

When no shape survives at mass $h$, the exterior cap drops to $h-1$. Recompute the common-center allowance, rank baseline and end scores with that smaller cap. Otherwise, test every pair of retained shapes, including repeats, for folded dot product greater than four at zero alignment. If all pass this strict test, two compact starts cannot differ by at least 27 on the exterior line. The two occupied spans would have at least thirteen intervening sites in each direction because the reverse route crosses the forty-site block. Their dot product would then contribute to a long overlap of four. Thus the occupied spans fit in at most forty exterior sites, of mass at most $3h$ by covering them with three fourteen-site windows. Every center with $r_i=h$ lies in this cover. This gives $\sum_i r_i\le(h-1)N+3h$.

## Maximum mass eight with exterior cap seven

Suppose the global fourteen-site cap is eight. Fix a mass-eight window whose exterior, after adding thirteen sites at each end, has cap seven. Number the 58 copies in circular order as $x_i$, with $x_{i+58}=x_i+729$. For $1\le g\le57$, let $P_g,L_g$ count starts with $x_{i+g}-x_i$ in $[0,13]$ and $[14,26]$. Thus $E=\sum_gP_g=(K-58)/2$, $P_g=0$ for $g\ge8$, and $\sum_gL_g\le52$. Mark the $m=P_7$ starting ranks of eight consecutive copies spanning at most thirteen sites.

For $a,b\ge1$ and $a+b\le10$ put $\sigma_{ab}=58+P_{a+b}+L_{a+b}-P_a-P_b$. When the whole span is at most 26, the summand for a start counts the number of the two segments longer than thirteen. Otherwise at least one segment is longer than thirteen, which also makes the summand nonnegative. The segment of rank length $b$ starts at $i+a$, so summing over all starts counts it exactly $P_b$ times when short. Use $\sigma_{ab}+\sigma_{ba}$ with coefficients
$$
(a,b,w)\in\{(1,4,15),(1,5,7),(2,4,9),(3,3,5),(1,6,12),(2,5,9),
(2,6,16),(3,5,5),(3,6,19),(4,5,2),(4,6,8),(5,5,13)\}.
$$
Let $D$ be their weighted sum and $T=\sum_{g\ge11}L_g$. The coefficient of $P_g$ is $-68$ for $1\le g\le6$ and $42$ for $7\le g\le10$. The coefficient of $L_g$ is at most $42$, and zero for $g\ge11$. Consequently
$$
68 E\le 240\cdot58+42\cdot52+110m-42T-D.
$$

Number the copies in the fixed window $0,\ldots,7$. Each marked interval must meet the padded block, since otherwise its eight copies would lie within a window in the exterior. A right mark $t\ge8$ must therefore lie at distance at most 26 from $x_0$. There are at most sixteen copies in these 27 sites by covering them with two fourteen-site windows, so $t\le15$. Apply the same reasoning to the left under $i\mapsto7-i$. Let $c$ count marks in $[-7,7]$, and let $T_0$ count the contributions to $T$ with both ends of rank in $[-7,14]$. Right marks $t\ge8$ and their reflected counterparts are the only marks outside this central interval.

For a right mark $t\ge8$, let $s$ be the number of its predecessors within thirteen sites, counting any at the same site. Thus $0\le s\le7$. Joining any of the last $s$ predecessors to $t+7$ gives $s$ spans at most 26, of which $(s-3)_+$ have rank gap at least eleven. These contribute to $T$ outside the range of $T_0$. For $a+b\le t$, the span with endpoint $t$ and rank gap $a+b$ also has length at most 26. Its terminal subspan of rank difference $a$ or $b$ is long exactly when that difference exceeds $s$. Thus the contribution to $42T+D$ from this mark is at least
$$
42(s-3)_++\sum_{a+b\le t} w\bigl(\mathbf 1_{s<a}+\mathbf 1_{s<b}\bigr).
$$
Each of these deductions from $D$ charges a distinct terminal or initial subspan in the corresponding directed split. The left costs follow by reflection, so they use initial subspans in the original direction. Their directed spans end at ranks at most seven, whereas those charged on the right end at ranks at least eight. The pairs charged to $T$ on the right have endpoint $t+7$ and start at least $t-7\ge1$. Their reflected counterparts have starting rank at most $-8$. They are distinct on the circle. Minimizing over $s=0,\ldots,7$ gives $73,96,126$ for $t=8,9,\ge10$, respectively. Thus each side adds at most $37+14=51$ to $110m-42T-D$, even if we ignore all marks of negative net contribution.

For the central term, a pair of marks $i,i+d$ with $4\le d\le7$ forces the interval from rank $i$ through rank $i+d+7$ to have length at most 26. The two marked intervals overlap, so their lengths add to at most 26. For $g=11,\ldots,d+7$, every start from $i$ through $i+d+7-g$ contributes to $T_0$. This gives $(d-2)(d-3)/2$ contributions.

If $5\le c\le7$, there are two marks at a distance $d$ between $c-1$ and seven. A mark at absolute rank at least $c-1$ pairs with zero. Otherwise the marks lie in $[-c+2,c-2]$, and two agree modulo $c-1$, giving distance $c-1$. If $c\ge8$, grouping marks by their residues modulo seven gives at least $c-7$ pairs at distance seven. The only class with three possible members is $\{-7,0,7\}$, and it contains zero. For each $g=11,\ldots,14$ the start intervals from these pairs have at least $c-7+14-g$ distinct starts, since every additional interval with a different first start adds at least one position. Thus $T_0\ge4c-22$. These bounds give
$$
110c-42T_0\le
\begin{cases}
440 & c\le4,\\
508 & c=5,\\
534 & c=6,\\
518 & c=7,\\
460 & c\ge8.
\end{cases}
$$

Adding the two outer contributions of at most 51 each leaves only $c=6$ possibly above 620. If a mark lies at rank distance one through four from zero, it gives at least four predecessors within thirteen sites of the corresponding outer rank eight. If that outer mark is present, its minimum charge rises from 73 to 91 by the displayed sum. If absent, the corresponding side already loses the possible gain of 37. Either way the total falls to at most 618. Otherwise the five nonzero central marks lie among $\pm5,\pm6,\pm7$, so some mark is at distance seven from zero. This gives $T_0\ge10$.

In all cases $110m-42T-D\le620$. Hence $68E\le240\cdot58+42\cdot52+620=16724<68\cdot246$. This proves $E\le245$ and $K\le548$.

## Maximum masses nine and ten with an exterior mass-eight window

For a compact first anchor of mass nine or ten, the separated-window test excludes an exterior window of mass nine. Once the first anchor orientation is fixed, take a mass-eight window in the exterior of its padded block $B$. Slide it to its first occupied site, which retains all eight copies. Any entering real site must be empty by saturation. Call this compact shape $W$, and pad it on both sides by thirteen sites, clipping at $B$, to make $G$. Use virtual zeros wherever this clips the forty-site block. An unfilled arc cannot run across $B$ or $G$ at any lag up to 26. If both residual arcs are nonempty, both cuts have their full forty sites.

Enumerate all compact first anchors and every oriented compact $W$. Retain pairs that pass the folded cross tests and admit a common binary assignment. For each pair, search for a third compact window compatible with a single lift of the two anchors. A residual fourteen-site window is separated from both anchors. At each tested third mass, add the three internal short-lag costs and check both channels for each pair. Deletion preserves these upper budgets. The first mass admitted by this test bounds the residual window mass $h$. If the test rejects every mass from five upwards, use $h=4$.

| First mass | Compact anchors | Folded pairs | Lifted pairs | Third cap 4 | Third cap 5 | Third cap 6 | Third cap 7 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 37,104 | 15,336 | 7,441 | 5 | 2,023 | 5,213 | 200 |
| 10 | 57,516 | 640 | 379 | 15 | 231 | 133 | 0 |

For each of the 200 pairs with cap seven, enumerate its allowable mass-seven third shapes. There are 579 shapes counted with their first and second anchor, with at most seventeen for any pair. Two separated mass-seven windows would have to fit the same joint lift of the two anchors and both windows. Their four internal short-lag costs share each budget, and each of the six cross relations must pass both long channels. Identical shapes fail at zero alignment since their folded product is at least seven. Testing the remaining shape pairs rules out separated mass-seven windows. Different remaining arcs are separated by the cuts, and in one arc start distances of 27 or more also give separation. The extreme compact starts therefore lie in one arc and differ by at most 26.

To bound their cover mass $C$, enumerate the intervening span. For start differences below fourteen require agreement on the overlap, and for differences above fourteen fill every gap site. Test each span against the residual cap, the internal overlap budgets and both anchors. Require a common lift of the two anchors and the span. The span has no more than forty sites, with virtual zeros if it reaches a cut. Its maximum mass $C$ is respectively $7,8,9,10,11$ for $185,10,0,3,2$ pairs. Each center with rank window mass seven lies in this cover, since a maximizing fourteen-site window can include that center. Thus $\sum_i r_i\le6N+C$ outside the two blocks. When $h\le6$ use $\sum_i r_i\le hN$ and $C=0$.

Put $b=h+1$ for $h\le6$ and $b=7$ for $h=7$, let $a_d=\min(h-1,2(27-d))$, and write
$$
P(X)=3(K_X-b|X|)-\sum_{d=14}^{26}a_dF_X(d).
$$
The slope-three rank bound gives
$$
3K\le 3b\cdot58+4\sum_{d=14}^{26}a_d-8+3C+P(B)+V(B,8)+P(G)+V(G,h).
$$
Here $V$ sums the two end scores. The former includes interactions with $G$ and uses the exterior cap eight. The latter counts interactions with the residual arcs and uses cap $h$. The two blocks contain at most $M+13$ and $8+13$ copies by the internal long-lag budget and rank count. At least fourteen copies remain, so the two triples used for the slack of eight are disjoint.

For a padded block $X=LAR$, every pair from $L$ to $R$ has distance at least fifteen. Dropping these nonpositive charges gives $P(X)\le P(LA)+P(AR)-P(A)$. The omitted margin is at distance at least 28 from the opposite exterior strip. Removing it preserves the strip's per-copy scores and can only relax the per-site capacities. This reduces the bound to two independent one-sided maximizations, subtracting the central $P(A)$ once.

In each one-sided search extend the fourteen-site anchor by thirteen sites. In the far case require all folded cross counts with the opposite anchor to fit, along with the sum of the two forced short counts. In the near case place the other occupied span after the one-sided block, with a gap from zero through twelve, and test the forced short and folded long counts on the union. On the left reverse the central anchor on fourteen sites and the opposite shape on its occupied span. For $B$, the two physical gaps add to $689-\operatorname{span}(W)$, so the allowed combinations are far–far, near–far and far–near. For $G$ both sides use the far test because its real sites are all separated from the first anchor. A clipped side has zeros in the overhang and no residual arc. Its actual end contribution is zero, which the relaxed nonnegative score bounds from above.

At a strip site, let $c$ be the digit at a fixed block site a distance $d$ away. Each new copy contributes $6c$ if $d<14$, $-a_dc$ at $14\le d\le26$ and zero beyond that. For $c>0$ the capacity at the strip site is at most the remaining forced short budget plus $2-c$ on a short lag, or the remaining folded long budget divided by $c$ and rounded down on a long lag. Use the minimum of these limits and two. Keep the largest positive per-copy scores, repeated up to their capacities, taking at most the strip cap. This relaxes the shared overlap requirements and gives an upper bound for each side.

The largest integer bounds on $K$ by residual cap are

| First mass | Cap 4 | Cap 5 | Cap 6 | Cap 7 | Survivors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 463 | 504 | 540 | 541 | 0 |
| 10 | 442 | 494 | 533 | — | 0 |

All 7,441 and 379 pairs, respectively, fall below the required 556.

## Three successive mass-eight windows at maximum mass eight

Suppose two successive padded cuts leave a third mass-eight window. Compact its occupied span as above and make its padded cut. Clip each new block at the earlier cuts, using virtual zeros in the corresponding mask. Any clipped block meets an earlier block at that end. Consequently distinct remaining arcs are separated by a deleted component of length at least forty. A residual window, including one padded with zeros, is separated from all three cores. The cuts start with a compact reflection representative for the first core and keep the orientations of the two later cores. The search tests both orders of the later cuts and includes both relative layer swaps wherever a core is placed near a side.

In fact any three pairwise separated occupied spans can be cut in this order. Each intervening gap has at least thirteen sites. If the first occupied site of one span lies within 26 forward steps of the first occupied site of another, all 64 cross pair units between the spans have distances from fourteen through 39. The same applies in the reflected direction. The budget at these distances is 104, so at most one unordered pair of spans can be close in this sense. Choose the first core outside that pair if there is one. Its padded cut misses both other occupied spans in either orientation, so the canonical reflection is allowed. In the remaining line take the rightmost core second. Its left padding cannot meet the leftmost core because the gap has at least thirteen sites. Compacting a window or padding a clipped one preserves its eight copies by saturation.

With each block of mass $8+e_i$, the pairs at rank gap at least eight give $e_i(e_i+1)/2$ units at distances fourteen through 39. These pairs lie in disjoint blocks and together have budget $4(40-14)=104$. If $\sum_i e_i\ge24$, convexity would give at least $3\cdot36=108$. At least eleven copies therefore remain. The first three and last three residual centers in the order after the first cut are distinct. They give the slope-three slack of eight, using their one-sided windows on their own arcs.

The layer test enumerates all 19,883 compact first cores and 348,933 jointly liftable ordered first–second pairs. Test the third core against the same two lifts. At each short distance add all three internal counts. For every pair of cores check both cross channels at all offsets. There are 798 shape triples after identifying the exchange of the two later cores and 1,298 joint lifts up to layer exchanges within each core. A repeated later shape fails the zero-offset folded budget. A fourth eight would already occur on the first core's list of compatible seconds. Testing that list against each fixed joint lift gives none. The largest residual cap admitted over the lifts of a triple is four, five, six or seven in respectively 16, 371, 408 and 3 triples.

For a fixed lift, maximize the two one-sided block scores as above. On the first block a side may be far from both later cores or near one of them. Two later cores cannot both be near the same side because their compact starts there would differ by at most twelve. The same later core cannot be near both sides of the first block, since the two gaps around the exterior sum to at least 675. On the second block only the last core can be near. On the third block both earlier cores use the far test. At a near side enumerate gaps zero through twelve and both relative layer swaps. Sum the budgets for the side, the near core in its actual placement and the internal short costs of the other core. In the far test use both long channels. Earlier cores clear every real site of the later blocks by at least thirteen intervening sites. Charge each mixed pair to the earlier of its two cuts, so the strip caps in order are eight, eight and the residual cap.

Let $h$ be the residual cap for a lift, $a_d=\min(h-1,2(27-d))$, and $b=h+1$ for $h\le6$. If residual mass seven is attained, take $b=7$ and let $C$ bound the mass covered by the residual mass-seven windows. In the other cases use $C=0$. With the one-sided scores $S_i$ computed using baseline $b$, the resulting inequality is

$$
3K\le3b\cdot58+4\sum_{d=14}^{26}a_d-8+3C+S_1+S_2+S_3.
$$

For the cap-seven lifts the only possible residual mass-seven windows have masks $(13477,0)$ and $(10571,0)$, with lift representatives $(8352,5125)$ and $(10250,321)$. Their short cost vectors are identical. No ordered pair, including a repeated shape, passes the separated cross test. For starts at distance one through 26, try both relative layer exchanges. For an overlap require agreement, then test the merged window with the remaining short budgets and both long channels. When there is a gap, leaving it empty only relaxes the test. Every attempt is incompatible. Thus there is only one compact start when seven is attained. Its seven copies cover every center with rank mass seven, so $\sum_i r_i\le6N+7$ and $C=7$. Reserve the common short cost vector in all side tests. For the same lift, also run cap six with the reservation and cover removed to bound the case where seven is absent.

The full integer bound by tested lift cap is 479, 499, 526 and 530, respectively. Each is below 556. This excludes three pairwise separated mass-eight windows when the global cap is eight.

## Two mass-eight cuts with residual cap at most seven

After the three-window exclusion, any pair of successive mass-eight cuts leaves residual cap at most seven, even when the local core test admits a third eight. For each folded pair, use the largest mass in seven, six or five admitted by some common lift of both cores and the residual window. If none fits, use cap four. Use that cap for all lifts of the pair, then refine the seven-window cover separately for each fixed lift.

For each fixed lift, grow each one-sided block from its core in order of occupied sites. Add a bit in either layer or in both. Test the newest fourteen-site window, the short costs, and both long channels, along with the possible far and near placements of the other core. Deletion can only relax these constraints, so a side can stop growing once no placement remains. The first two cuts use strip caps eight and $h$, respectively. Apply the same slope-three numerator as in the attained-eight case. The two cut blocks have at most 21 copies each, leaving at least sixteen residual copies for the end slack.

At cap seven let $U$ be the bound before adding a cover. Its rank baseline uses $\sum_i r_i\le6N+C$ for a cover of mass $C$. Since the residual mass is at most 42, $U<514$ suffices. Otherwise choose groups of compact mass-seven starts by the greedy rule below, separately on each residual arc. The first windows of distinct groups have only long cross distances. Test all compatible mass-seven lifts with both fixed cores and the simultaneous short and long budgets to bound the group count up to three. One group weighs at most 21. With at most two groups and $D=556-U>0$, each member of a two-span cover reaching $D$ must weigh at least $D-21$.

Enumerate every feasible extreme-start span of the tested mass. Require a common lift with the two original cores. If a single span reaches $D$, reserve its internal short costs when scoring the two padded cuts. Those edges lie outside both cuts. For two possible groups, enumerate every compatible pair of first seven-window lifts. Their internal short edges are disjoint, since distinct first starts in the same arc differ by at least 27. Reserve the sum of their short costs in the two one-sided block maximizations and take the greatest resulting score $U_2$, bounded above by $U$. A two-group cover must then have mass at least $556-U_2$. The list selected with the original threshold includes every pair meeting this stronger one.

If the two spans are on distinct arcs or have at least thirteen intervening sites, check both cross channels at every relative alignment. Also check the combined internal short costs and long counts through distance 39 against the remaining budgets. Otherwise the starts differ by at least 27 and their actual offset is at most the length of the first span plus twelve. Try both orders and relative layer swaps. Require agreement on the overlap and count the union once. Check its mass and overlaps with the two original cores' internal costs reserved.

For the fixed core lifts $(14336,31)$ and $(585,585)$ at first anchor 9604 the unreserved score is 541. The two-group reservation lowers it to 537, so the two spans must cover at least 19 copies. No compatible union does so. The single-group test gives at most 552 for this pair.

The complete replay uses the following disjoint ranges. The third-eight column counts pairs for which the core test alone accepts a third eight. Those pairs still use the three-window exclusion before the residual cap test.

| First anchors | Shape pairs | Joint lifts | Third eight | Maximum bound |
| ---: | ---: | ---: | ---: | ---: |
| 1–6,000 | 95,017 | 570,970 | 241 | 555 |
| 6,001–9,700 | 138,906 | 815,044 | 403 | 555 |
| 9,701–14,239 | 56,303 | 327,890 | 202 | 555 |
| 14,240–19,883 | 58,707 | 483,141 | 195 | 555 |
| 1–19,883 | 348,933 | 2,197,045 | 1,041 | 555 |

There are 13,628 pairs at residual cap five, 281,937 at six and 53,368 at seven. The corresponding upper bounds on $K$ are 482, 532 and 555. The cap-seven score reaches the cover test on 688,584 lifts. Of these, 687,270 close with the initial group count and 1,314 use the span refinement. The two-span placement test runs on 90 lifts. Every interval has zero survivors.

To exhaust maximum mass eight, take any compact maximum window and its padded block. If the exterior has cap seven, the isolated-window bound gives $K\le548$. Otherwise a second mass-eight window occurs in the exterior. After the second cut, a third eight would give three pairwise separated occupied spans, excluded above. The two-cut census therefore applies and gives $K\le555$. Both bounds contradict the required 556.

## Weighted ranks for exterior cap seven

Let $B$ be the padded block, $N=58-|B|$, and $E=(K-58)/2$. This counts unordered near pairs of distinct copies, including pairs at one site. Write $E_B=(K_B-|B|)/2$ and $E_X$ for the exterior count. Assume the exterior has cap seven.

Index the exterior copies cyclically in their order along the line, breaking ties consistently. A forward span crossing the cut exceeds 26. For rank gaps $a,b$ let $X,Y$ indicate near first and second legs, $J$ a near whole span and $L$ a whole span at distance 14 through 26. Then
$$
X+Y\le 1+J+LXY.
$$
Indeed, two near legs have total length at most 26. Sum over starts, using both orders of each split and counting an equal split twice, with weights
$$
\begin{aligned}
(a,b,w)\in\{&(1,4,6),(2,3,9),(1,5,14),(2,4,4),(3,3,3),\\
 &(1,6,14),(2,5,7),(2,6,14),(3,5,6),(4,4,1),\\
 &(3,6,13),(4,5,8),(4,6,14),(5,5,7)\}.
\end{aligned}
$$
The constant is $240N$. The near-leg coefficients at gaps one through six are $68,68,68,68,98,110$. The whole-span coefficients at gaps five through ten are $30,42,42,42,42,42$. A near pair cannot have gap seven or more, since it would enclose at least eight copies. Subtraction of the near whole spans leaves $68E_X$.

For an exterior pair at distance 14 through 26 the last term charges at most 42 in total and at most 14 per common center copy. The first bound follows from the whole-span coefficients. For the second, a center determines the two rank gaps and their ordered weight is at most 14, including the doubled equal splits. Use prices $p_d=42$ for $14\le d\le24$, $p_{25}=28$ and $p_{26}=14$. At 26 a doubled midpoint uses both units of the lag-13 short budget, forcing single endpoints. Thus at most one pair needs an extra 14.

At 25 a charge above 28 needs at least three center copies. The sites $x,x+12,x+13,x+25$ are occupied and at least one middle site is doubled. Each doubled site forces a unit at each of lags 12 and 13, with an edge between doubles forcing two. At most two sites are doubled. If there are two, both budgets are exhausted. A different configuration would have to share an edge of each length. The length-12 edges start at $x,x+13$ and the length-13 edges at $x,x+12$. A nonzero shift would have to be both $\pm13$ and $\pm12$, which is impossible. The endpoints give at most two pairs of copies because at least one double is a center. If all such configurations have just one double, it is a center and the endpoints are singletons. Its forced length-13 edge identifies the center and one endpoint. The other endpoint lies twelve sites on the other side of the center. Thus at most two configurations fit the budget. In either case the total extra charge at 25 is at most 28.

Let $V_L,V_R$ be the two end scores with near reward 68 per block copy and long charges $p_d$ as in the strip calculation above. The bound is
$$
68E\le 68E_B+240N+\sum_{d=14}^{26} p_d(4-F_B(d))+42+V_L+V_R.
$$
Every mixed near pair meets an end strip. The mixed long charges outside the strips can be dropped. The code reduces the extra allowance at 25 if fewer than two pairs remain, and omits the extra 14 at 26 if that lag is exhausted or the block already forces a short match at 13. It uses this inequality for direct rejection only.

If the entire circle has cap seven, use the same rank sum around all 58 copies without a cut. The forward spans count each near pair once, including ties. Now $B$ is empty and there are no end scores. Hence
$$
68E\le 240\cdot58+4(11\cdot42+28+14)+42=15978.
$$
This gives $E\le234$ and $K\le526$, excluding all maximum masses at most seven.

### A mass-nine anchor with at most three added copies

Assume the global fourteen-site maximum is nine. For the anchor alone, $E_B=36$, $N=49$, and there are no end scores. The right side is at most 16,266, against the required $68\cdot249=16932$. Define
$$
\begin{aligned}
f(t)&=42t-28\min(t,2)-14\min(2,(t-2)_+),\\
g(t)&=68t-240-
\begin{cases}
f(9-t),&t\le2,\\
42(9-t)-28,&3\le t\le4,\\
42(9-t),&t\ge5.
\end{cases}
\end{aligned}
$$
Here $f$ bounds the long charges for $t$ anchor copies from below, since at most two copies lie at each of distances 25 and 26 on that side. An added copy sees all nine anchor copies within 26 sites. If it reaches distance 26 it sees at most one anchor site within thirteen, and if it reaches 25 it sees at most two. Thus with $t$ near anchor copies the increase before padding and strip interactions is at most $g(t)$.

For $n\le3$ added copies on one side, number them outward, allowing ties. Their near counts satisfy $t_{i+1}\le t_i$ and $0\le t_i\le9-i$, since the first $i$ copies and the near anchor copies of the $i$th fit in fourteen sites. A strip copy near any added copy sees a terminal segment of these copies. If that segment starts at $i$, the $t_i$ near anchor copies are all at distances 14 through 26 from the strip copy. Charging just those anchors, and allowing every mutual pair of added copies to be near, gives an increase at most
$$
\sum_{i=1}^n g(t_i)+68\binom n2+
7\max\left(0,\max_{1\le i\le n}\{68(n-i+1)-f(t_i)\}\right).
$$
Over the indicated integer ranges the maxima for $n=1,2,3$ are 262, 482 and 660, attained at the initial segments of $(8,7,6)$. Omitting the maximizing tuple for one or two copies gives 152 and 372, respectively.

Opposite margins have distances at least fifteen. With one copy on each side the increase is at most $152+262$ unless both counts are eight. In that case at least seven common near anchor copies occupy at least four sites, so the cross distance is at most 23 and costs 42. Thus up to two added copies give an increase at most 482, hence $K\le550$. For a two-plus-one split the increase is at most 634 unless the counts are $(8,7)$ and $(8)$. Then each of the two copies shares at least six near anchor copies with the opposite copy. These occupy at least three sites, so both cross distances are at most 24. Deducting 42 twice gives $482+262-84=660$. In all cases up to three added copies give
$$
68E\le16266+660=16926<16932,\qquad K\le554.
$$

## Cap-seven searches at maximum mass nine or ten

The separated tests exclude a second exterior window of mass nine. After the attained-eight branch, start with cap seven and lower it whenever the corresponding compact family is empty. For an anchor $A$ and its margins $L,R$ use the slope-three numerator from the two-block calculation with $b=h+1$ and no cover saving. The upper bound on $P(LAR)$ by $P(LA)+P(AR)-P(A)$ and the independent strip scores allow sorting the right extensions. For each left extension keep every join with numerator at least $3\cdot556$. Only the remaining suffix is skipped, before testing full-block validity. The count of skipped joins therefore includes some invalid blocks.

For each valid block try the ordinary and short-leg bounds and, at cap seven, the weighted rejection. For the surviving blocks enumerate the lifts and exterior shapes as above. At the first nonempty palette of mass $h$, every uniform slope bound still uses a cap at least $h$. Thus if the maximal windows are localized, the cover saving can be subtracted once. Further tests take minima with independent bounds. The exact strip test maximizes the score of each end over thirteen sites with the exterior cap, the original maximum and the lift constraints. For each slope the score is a sum over copies. A site with nonpositive score at slope four has nonpositive score at every smaller slope. Deleting its copies preserves every upper bound and restricts a lift to the remaining sites. Thus an optimum for each slope occurs among extensions using only the positive sites. Enumerate their occupied positions in increasing order, treating skipped sites as zeros. Test the binary lift only when the score improves some current maximum, and continue the search even when the present prefix fails to improve it. At mass nine, for a positive ordinary center price above four, test whether a subword of that mass fits in $27-d$ sites and passes the separated folded and forced short tests with the anchor. By deletion, failure permits lowering the price. Stop at four or at the first success. Use the revised price in both the pair allowance and the strip charge. A separately charged distance retains price zero.

For $h=6,7$ the following test can improve the uniform exact-strip bound $U$. Choose the first compact start of mass $h$, group all starts up to 26 positions beyond it, and repeat at the next uncovered start. Three chosen starts would be pairwise separated. For each fixed block lift, retain the lifted windows compatible with the central anchor and the remaining short budgets of the whole block. Join two if their cross channels pass and their short costs fit together. Check the combined short costs for each triangle. A repeated lift fails at zero alignment. Thus absence of a triangle for every block lift permits at most two groups.

Each group covers at most forty sites of mass at most $3h$. Enumerate its two extreme windows, agreeing on the overlap and filling every gap of length one through twelve, or use a single window for a single start. Test the span's cap, budgets and lift. With two groups the starts differ by at least 27, so the spans share at most thirteen sites. For spans $X,Y$ one may therefore require
$$
F_B(d)+F_X(d)+F_Y(d)\le4\qquad(14\le d\le39).
$$
Short pairs are checked separately since they can overlap. A cover of mass $C$ gives $K\le U-(N-C)_+$, since each slope multiplies the rank sum by that slope. For $U\ge556$ a survivor requires $D=\max(0,N-(U-556))$ covered copies. Test one span reaching $D$ or two spans each of mass at least $\max(0,D-3h)$. Failure gives $K\le555$. This uses the uniform bound before any cover deduction.

The interval commands above give the following counts of blocks with a lift after the initial bounds. Every interval has zero survivors and maximum bound 555.

| Mode | First anchors | Liftable blocks |
| --- | ---: | ---: |
| Mass nine, cap seven | 5000–5020 | 221 |
| Mass nine, cap seven | 5501–5520 | 33 |
| Mass nine, cap seven | 8800–8900 | 8,146 |
| Mass ten, cap seven | 46001–46020 | 1,771 |

As a check on the weighted rejection, take four blocks with no doubled sites. Their occupied masks in order are $4186112,1077927936,4186128,12558336$. The earlier bounds were $560,556,556,560$. The weighted bounds are $536,534,534,536$. The mask of a block counts from its leftmost padded position, so its central fourteen sites begin at bit 13.

For maximum mass ten, the complete cap-seven replay covers all 57,516 first anchors. The initial join bound skips 53,279,589,990 joins. Among the remaining joins, 78,499,193 blocks pass the folded budgets and 13,866,113 have a binary lift after the initial bounds. The extreme-cover test evaluates 16 blocks and gives at most 553 on those cases. The overall upper bound is 555 with zero survivors. The complete run at [the preceding verifier revision](https://github.com/the-omega-institute/trureturing-experiments/blob/77bdbb158c12c3ca70845a69c3a1c98024dd4c42/experiments/omega-waist-lag-715/anchor-bound.rs) used the exact end search before the positive-site pruning. The latter preserves the exact score as shown above. Together with the attained-eight result this exhausts maximum mass ten.


## Maximum mass nine with exterior cap seven

The following count uses a shared long-pair budget to bound the contribution of the padded block and its exterior. It leaves one equality case in the relaxation. A second anchor in that configuration makes its padding too heavy, which excludes it.

Use $E=(K-58)/2=249$. At distances 14 through 26 there are 52 unordered long pairs. Charge each pair either one unit, for the ordinary budget 52, or $P(j)=2+\mathbf1_{j\ge2}+\mathbf1_{j\ge3}$ for the weighted budget 199. Here $j$ counts its common near centers, with copies at a doubled site counted separately. At distance 26, at most one pair has two centers and none has three. At distance 25, at most two pairs have three centers, by the shared short-lag budget argument above. Thus the two indicator sums are at most 49 and 46, giving $2\cdot52+49+46=199$.

### Exterior recurrence

Number the exterior copies in line order and let $z_i$ be the number of near predecessors of copy $i$, with $z_j=0$ for $j\le0$. These predecessors form a suffix, so $0\le z_i\le\min(6,i-1,1+z_{i-1})$. For $k=z_i>0$ put $h=i-k$. For $0\le o\le\min(2,k-1)$, the $(z_{h+o}-o)_+$ near predecessors of copy $h+o$ strictly before $h$ are long from $i$ and within distance 26. They have $h,\ldots,h+o$ as common near centers. Thus the ordinary charge at $i$ is $z_h$, and the weighted charge is
$$
2z_h+\mathbf1_{k\ge2}(z_{h+1}-1)_+
    +\mathbf1_{k\ge3}(z_{h+2}-2)_+.
$$
For $k=0$ the charge is zero. Different $i$ charge different right endpoints. For each current state of six most recent predecessor counts, append $k$ with the indicated bound and add $k$ to the near score. For each number of copies yet to append and each available budget, keep the greatest possible score over these choices, deducting the charge at the step. An empty prefix has six zeros. Starting there, the upper bound $k\le1+z_{i-1}$ also ensures $k\le i-1$. This recurrence permits unrealizable count sequences, so its optimum bounds every actual sequence.

### Block and strip charges

Write $t$ and $s$ for the two outward lists of near anchor counts in the padded margins, with lengths $a,b\le9$. Each satisfies $0\le t_i\le\min(t_{i-1},9-i)$ and $t_0=9$, and likewise for $s$. The block near count is
$$
36+\binom a2+\binom b2+\sum_i t_i+\sum_j s_j.
$$
Each omitted anchor copy for addition $i$ is long and has all $t_i$ near anchor copies as centers. For opposite additions with $t_i+s_j\ge10$, at least $t_i+s_j-9$ anchor copies are common near centers. The pair is long and within 26. Use these charges for the internal pairs, counting each just once.

At one exterior strip, the $j$th contributing copy sees a suffix of $u_j$ of the $q$ additions in that margin. The positive $u_j$ decrease weakly. The contributing copies form a prefix of length $d\le7$ and have $u_j+j\le9$ since the corresponding copies all lie in fourteen sites. For the ordinary budget allow seven optional suffix choices independently, with choice $u>0$ adding $u$ near pairs and charging $q-u+t_{q-u+1}$ long pairs. The charge covers the earlier additions omitted by that suffix and the near anchor copies of its first visible addition. Its pairs have one endpoint in the strip, so they are disjoint from block and exterior charges.

For the weighted budget enumerate the nested positive suffix sizes on both sides. A skipped addition for strip copy $j$ has $u_j$ common centers among its near suffix. It also has every earlier strip copy that sees the skipped addition as a common center, since all the contributing strip copies are mutually near. The anchor copy numbered $v$ from the near end of the anchor, for $1\le v\le t_{q-u_j+1}$, has at least $\#\{i\ge q-u_j+1:t_i\ge v\}$ common centers in the suffix. Charge $P$ at each of these lower center counts. These deductions use precisely the mixed pairs just described for the ordinary budget.

On the side with at least as many additions, initialize the exterior recurrence with the clique of $d$ contributing copies, whose predecessor counts are $0,\ldots,d-1$. The next exterior copy has $0\le k\le\min(d,6)$ near predecessors, the last $k$ of that clique. At any addition seen by $v>0$ of these predecessors it is long and lies within 26, with at least $v$ common centers. Charge $P(v)$ for that pair and use the weighted exterior recurrence at this first step. These new mixed pairs have a different exterior endpoint from every earlier strip charge. Maximize over the two strip lists and this first step, then continue the exterior recurrence on the remaining ranks.

### Finite bounds and the second anchor

For each total padding count $n$ enumerate all marginal lists with lengths $a+b=n$ and $a\le b$. The ordinary budget gives these bounds, using $49-n$ exterior copies.

| Padding $n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Bound on $E$ | 231 | 237 | 239 | 246 | 248 | 250 | 249 | 252 | 249 | 243 | 236 | 216 |

At padding 12 through 18 the block alone exceeds the long-pair budget. Only 28 pairs of lists reach 249 in the ordinary test. The weighted test on those same lists admits one configuration at 249. Its left margin is empty, the right near counts are $(8,7,6,5,4,3,2,1)$, the right strip sizes are $(8)$, and the first outside count is $k=1$. The left strip is empty. The integer program asserts both the census and these equality conditions.

Let $p$ be the site of the first right addition, $s$ the first exterior copy on that side, and $s'$ the next. The eight right additions and $s$ lie in $[p,p+13]$, and also in $[s-13,s]$. Each is a new maximum window of mass nine. Choose the canonical orientation on their common occupied span. The first addition saw eight copies of the old anchor in $[p-13,p-1]$. If the new anchor is $[p,p+13]$, these are in its left margin. If it is $[s-13,s]$, they are also in its left margin. The cap nine puts them strictly before $s-13$, and $p-13\ge s-26$. In either orientation $s'$ lies beyond the central window by the cap nine. Since $k=1$, it satisfies $s'\le s+13\le p+26$, so it belongs to the right margin in either orientation. Thus the new padded window has at least nine additions. The attained-eight test for the chosen canonical orientation excludes a mass-eight window in its exterior. The ordinary budget has already excluded all padding counts nine through 18 under exterior cap seven. This contradiction excludes maximum mass nine.

## Maximum mass eleven

### An exterior window attains mass eight

The separated $(11,9)$ test rejects every pair, so the exterior cap is eight. The exhaustive $(11,8)$ joint test reaches 1,890,734 complete assignments after the endpoint filters. Thirty ordered pairs pass the remaining folded and binary checks. Keeping both starts occupied and choosing the first anchor's smaller reflection on its occupied span gives the six pairs below. The two entries of each mask pair record occupied and doubled sites.

| First window | Second window | Joint lifts up to layer exchange | Compatible separated mass-five shapes |
| --- | --- | ---: | ---: |
| $(2047,0)$ | $(10243,10243)$ | 304 | 208 |
| $(2047,0)$ | $(12293,12293)$ | 304 | 208 |
| $(3071,0)$ | $(12293,12293)$ | 160 | 94 |
| $(3071,0)$ | $(12297,12297)$ | 76 | 79 |
| $(3071,0)$ | $(12301,12289)$ | 1 | 22 |
| $(6139,0)$ | $(12293,12293)$ | 80 | 34 |

For each pair, test every compact third shape of mass six separated from both windows. Use a single assignment of layers for all three windows, the sum of all three internal short-lag counts, and both long-channel tests for each pair. None passes. Deleting copies preserves the tested upper bounds, so the separated third-window cap is five.

Let $B$ be the padded forty-site block around the first window. Let $G$ be the second window with thirteen sites on each side, clipped to the exterior of $B$. The second window starts and ends at occupied sites in every row. At least one margin is full because the exterior of $B$ has 689 sites, so $G$ contains at least 27 sites before padding. The two remaining arcs cannot interact at distances up to 26 across $B$ or $G$. Every interval of at most fourteen sites in either arc is separated from both anchors and has mass at most five, also when the arc is too short to contain fourteen sites. Use zeros for the clipped margin of $G$ in the enumerator. Rank separation within the two blocks bounds their masses by $11+13$ and $8+13$, respectively, leaving at least thirteen copies. In the order given by the two remaining arcs, the first and last triples of exterior copies are disjoint and give the slope-three slack of eight. Neighbors of such copies are counted within their own arc.

Put $a_d=\min(4,2(27-d))$ for $14\le d\le26$. For a padded block $X$, write $V(X,h)$ for the sum of the two end scores at slope three, permitting at most $h$ copies per end strip. Write $K_X$ for the internal near total, $F_X(d)$ for the folded pair count, and $|X|$ for the mass. The block contributes

$$
S(X,h)=3(K_X-6|X|)-\sum_{d=14}^{26}a_dF_X(d)+V(X,h).
$$

Use $S(B,8)$ to count interactions from $B$ into its entire exterior, including $G$. Use $S(G,5)$ for interactions from $G$ into the remaining arcs. A clipped end of $G$ has no interaction with these arcs at distances up to 26 through $B$, and the padded score is an upper bound there. Each end-strip score includes the deduction for its mixed long pairs. For pairs within the remaining arcs, their common-center counts are bounded by $a_d$. After accounting for the internal and mixed pairs, the initial allowance is $4\sum_d a_d=200$. At slope three the rank contribution and the slope's constant term are together at most $18$ per remaining copy, so

$$
3K\le18\cdot58+200-8+S(B,8)+S(G,5).
$$

For the three first anchors in the table, 131 padded blocks admit a binary lift and a compatible exterior mass-eight shape. Global reflection followed by translation to an occupied start can move the padded block boundary. Include the two reflected first masks 4093 and 7165 with the reflected second shapes. They add 47 and 23 blocks, giving 201 blocks with $S(B,8)\le165$. Each second window's span is fourteen sites, so reflecting it reverses the entire padded block and preserves its score. Enumerate $G$ using exterior cap eight. The restriction of its lift to the second window must match a joint assignment up to layer exchange, and the internal short costs of $G$ and the first anchor must fit together. In table order the allowed block counts are $1226,1226,1226,1022,828,1226$. Their respective score maxima are $68,68,68,96,106,68$. These independent maxima give $3K\le1507$ and hence $K\le502$.

### The exterior has cap seven

Test compact exterior shapes successively at masses seven, six and five. Before forming padded blocks, lower the cap when no shape of that mass is compatible with a common assignment of the anchor and shape layers. After enumerating each block, apply the full block test with near placements as above. Recompute at the smaller cap when the retained set is empty. At mass six use the endpoint intersection and short-budget deductions below, and the signed alignment test described for mass twelve.

At mass seven, two endpoints of a long pair with six common center copies would fill their two fourteen-site windows. Align the left endpoint at the first occupied site and the right endpoint at the last occupied site of the corresponding shapes. If no two shapes can give an intersection of mass six with consistent occupancies, replace the common-center coefficient by $\min(5,2(27-d))$.

When every ordered shape pair has a signed alignment above four, all the mass-seven compact starts lie within 26 sites. Let their extreme starts differ by $g$. For $1\le g<14$ their fourteen-site windows must agree on the overlap. At $g=14$ they abut. For $15\le g\le26$, test the union with the gap empty and allow at most seven copies for the omitted gap. The gap constraint follows from its length of at most twelve. Test the resulting word for the window cap, the remaining folded pair budgets after the fixed block, the forced short budgets, and the existence of a binary lift. A compact start is obtained by shifting the window to its first occupied site. Because it already had mass seven, all entering sites are empty, with virtual zeros used if they lie beyond the exterior. Thus these tests retain every actual pair of extreme windows.

Let $C$ be the maximum total of the union mass and gap allowance among the retained placements, including a single start of mass seven. All mass-seven windows belong to the interval from the first start to the end of the last window. Thus $\sum_i r_i\le6N+\min(N,C)$. The ordinary forty-site cover leaves 49 cases at the threshold 556, all with mass seven. Each passes the signed alignment test for localization. Using the extreme-start cover bounds all 49 by 553. Every other retained block already had an integer bound of at most 555.

## Maximum mass twelve

The joint $(12,7)$ test checks 12,156,506 complete assignments after the endpoint filters and finds no lift, so the exterior cap is six. Among the 11,533,244 liftable blocks at the threshold, the numbers with zero, one or multiple mass-six shapes are 11,528,881, 3,568 and 795. The cap-five recomputation and the mass-five shape test close the empty sets, including 28 cases that need the cap-four bound. Of the blocks admitting mass six, 199 require the endpoint intersection and rank refinements described below for mass thirteen. These leave 22.

For the last 22 blocks, test all 27 alignments of every ordered pair of retained mass-six shapes, including repeats. Write $C_s(x,y)=\sum_j x_j y_{j-s}$, extending both shapes by zeros outside their fourteen sites. There are 224 ordered pairs. In 84 of them $C_0\le4$, but in all 224 there is some $s\in[-13,13]$ with $C_s>4$.

If two compact starts on the exterior line differed by at least 27, every alignment of their occupied spans would use a long lag. The shortest forward distance is at least $27-13=14$, and the route in the other direction crosses the forty-site block. Each $C_s$ is part of the folded overlap at its corresponding distance. The alignment with $C_s>4$ therefore rules out this separation. This argument also covers shifts that align two doubled sites, since $C_s$ counts all copies.

The mass-six spans fit in at most forty sites, so the rank sum is at most $5N+18$. Using this saving in the ordinary cap-six bound gives $K\le550$ across the 22 blocks. The largest bound over the full mass-twelve search is 555.

## Maximum mass thirteen

The separated $(13,7)$ test checks 85,844 complete assignments after the endpoint filters and rejects every one. The exterior cap is six. Of the 12,126,512 liftable blocks reaching the initial threshold, 12,125,388 have no mass-six exterior shape, 923 have one, and 201 have two or more. Recompute at cap five for empty shape sets, and apply the forty-site cover where every zero-alignment product exceeds four.

The resulting 24,701 blocks are tested further. In 24,644 blocks both mass six and mass five are absent. The cap-four recomputation bounds $K$ by 526. Three blocks admit mass five and no mass six. For each of these blocks every pair of retained mass-five shapes passes the strict zero-alignment test, so the cover bounds $K$ by 533. The other 54 blocks admit mass six. The following two tests strengthen the bound for them.

First, consider an exterior pair with endpoints at $0,d$, where $14\le d\le26$, after translating the exterior coordinates. Five common center copies would force the windows $[0,13]$ and $[d-13,d]$ to each contain exactly six copies. Both windows exist in the exterior, since they are contained between the two endpoints. The left window's compact shape starts at zero. Place the right window's compact shape with its last occupied site at $d$. The two windows must agree on every digit in their intersection, and that intersection must contain at least five copies. Test this condition for every ordered pair of retained shapes and every offset $d-13$. If none passes, replace the common-center coefficient by $\min(4,2(27-d))$. Use this coefficient in both the pair allowance and the end-strip scores. The cap on the mass of each end strip remains six.

Second, suppose the only retained mass-six shape already forces two same-layer matches at a short lag $d$ with budget two. Each edge between digits $u,v$ forces $(u+v-2)_+$ matches. For two different compact starts, the last edge of positive forced weight at the later start lies strictly beyond the last such edge at the earlier start. Its origin is distinct modulo 729 because the exterior is a line of length 689. It adds at least one match to the two already forced, even if the windows overlap. This is impossible. The unique possible start confines all copies with $r_i=6$ to one mass-six window, giving $\sum_i r_i\le5N+6$. For the other shape sets the code retains the forty-site cover $5N+18$ where the zero-alignment test applies and otherwise uses $6N$.

All 54 blocks fail the resulting bound, with $K\le548$. The maximum over all blocks retained by the mass-thirteen scan is 555.

## Maximum mass fifteen

Of the 162,822 liftable candidates, 162,807 have no compatible shape. Every exterior fourteen-site window then has mass at most four. Recompute the whole rank bound with $h=4$, including its center allowance and its end scores. The greatest bound in this class is 554.

Fourteen other blocks have one compatible shape and one block has two. In all fifteen cases, the zero-alignment folded dot product of any two compatible shapes, allowing repeats, is greater than four. The two-shape block has occupied and doubled masks $(662691840,3145728)$. Its shapes have masks $(11267,0)$ and $(11265,1)$, with mutual dot product five. The cover gives $\sum_i r_i\le4N+15$. Substituting this for $5N$ in the ordinary bound gives at most 539 across the fifteen cases. The blocks pruned at the initial stage have upper bound at most 555.

## Maximum mass fourteen

Of the 6,146,695 liftable blocks at the threshold, 6,146,624 have no mass-six exterior shape. Recompute with cap five. The other 71 have a single mass-six shape each, so the cover gives $\sum_i r_i\le5N+18$. These tests leave 147,718 blocks. Of these, 147,677 have no mass-six or mass-five shape and give at most 542 with cap four. Another 33 admit mass five but no mass six. All pairs of their compatible mass-five shapes have dot product greater than four, giving at most 536 after localization.

The last eight blocks reach 556. Their anchor masks are $(731,731)$, $(1023,585)$, $(1755,730)$, $(2047,292)$, $(2925,876)$, $(5851,728)$, $(6141,292)$ and $(7163,584)$. Each block is its anchor with thirteen zeros at each end, so $K_B=196$, $N=44$ and there are no mixed near pairs. Their only compatible mass-six exterior shape has masks $(14343,0)$, with singleton sites $0,1,2,11,12,13$. In particular, a mass-six window with this shape fills its entire span from the first to the last site.

For an exterior pair at distance $14\le d\le23$, five common center copies would force two mass-six windows. The first starts at the left endpoint and the second ends at the right endpoint. Each contains all five centers and its own endpoint. Their starts differ by $d-13$ in $[1,10]$. The shape cannot agree with its translate on the overlap for any such shift. The shifted first site requires shift one or two, and the shifted site two would then fall at the empty site three or four. Thus each pair has at most four center copies. At distance 24 five common copies would also force mass six in both windows. They would have to be singletons because the only permitted shape has no doubles, yet the common interval has just three sites. At distances 25 and 26 the position count alone gives at most four and two copies.

Use the resulting coefficient $\min(4,2(27-d))$ instead of the original mass-six coefficient. The block has no long pairs, so the common-center allowance is $4(12\cdot4+2)=200$. The mixed scores are nonpositive. At slope three we obtain

$$
3K\le 3(196+5\cdot44+18)+3\cdot44+200-8=1626.
$$

Thus all eight have $K\le542$. The largest bound over the full mass-fourteen scan is 555.

## Maximum mass sixteen

Checking the end strips and the shared short-lag budgets leaves 43 of the 92 liftable candidates. For these, test every mass-four window separated from the entire known block using one joint binary assignment. When no such window is possible, $r_i\le3$ outside the first and last 26 exterior sites. Four exterior fourteen-site windows cover those end strips, giving $\sum_i r_i\le3N+16$. This closes 42 cases.

The exceptional block has occupied and doubled masks $(301982208,1966080)$. Its unique compatible distant shape has singletons at sites $0,1,12,13$. Up to exchanging the two layers, the block has one lift and the four singletons lift to $\{0,1\}$ and $\{12,13\}$. Two occurrences at start distance at least 27 would produce four matches in one channel at their zero alignment, exceeding two. The far starts therefore have pairwise circular distance at most 26. Lift their starts within 26 of a reference start. The lifted diameter is at most 52, so it equals the circular distance of the endpoints and is at most 26. The complement's forty-site cut cannot split this cluster. Its windows lie in at most forty sites, of mass at most twelve by covering them with three exterior fourteen-site windows. Therefore $\sum_i r_i\le3N+28$. For this block $N=40$, $K_B=314$, the refined center allowance is 134, and both end scores at slope three are zero. The uniform rank sum $4N=160$ gives numerator 1668 and bound 556. Substituting the new rank sum 148 gives 544. Every block then falls below the required value 556.
