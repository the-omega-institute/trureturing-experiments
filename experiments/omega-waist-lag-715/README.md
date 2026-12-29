# Excluding maximum folded window masses fifteen and sixteen

Consider the prescribed mismatch fractions $2(14\min(j,1)+2\min(j,7))/729$ at lags $0\le j\le715$. No cyclic binary word of length $1458$ matching them can have maximum folded mass fifteen or sixteen in fourteen consecutive sites. Folding adds the two bits at sites $i$ and $i+729$. The required ordered near-pair count is 556. The bounds below give at most 555 for either maximum mass. The lag-716 result covers all window masses for a longer observation interval. [Lag-716 proof and certificate links](https://github.com/the-omega-institute/trureturing-books/pull/11880)

## Reproduce the exclusion

Run from this directory with Rust 1.95 or later. Everything is evaluated with integer arithmetic. The binaries may be removed after the checks finish.

```sh
scratch=$(mktemp -d)
for unit in separated-pairs anchor-bound; do
  rustc --edition=2024 -O -C overflow-checks=yes "${unit}.rs" \
    -o "$scratch/$unit" || exit
done
"$scratch/separated-pairs"
"$scratch/separated-pairs" --lifted
"$scratch/anchor-bound" 15
"$scratch/anchor-bound" 16
```

The separated pair searches reject every separated $(15,6)$ pair in the folded test and every $(16,5)$ pair in the joint layer test. The anchor searches report the following complete counts. Candidates at an upper bound of 556 advance to the next test.

| Maximum mass | Compact anchors | Forty-site blocks | Initial bound at least 556 | Blocks admitting a lift among these | Final survivors | Greatest final bound |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 6,301 | 3,780,660 | 916,029 | 162,822 | 0 | 555 |
| 16 | 875 | 319,770 | 12,018 | 92 | 0 | 555 |

Maximum masses 8 through 14 remain open at lag 715.

## Folded constraints

Let $A(d)=\sum_i x_i x_{i+d}$ be the oriented cyclic overlap of the original binary word and $w$ its weight. Complement the word if necessary so $w\le729$. At a nonzero observed lag, half the mismatch count is $28+4\min(d,7)$, so the plateau gives $w\ge56$. Write $w=56+c$. The total of the observed half-counts, including their reflected lags, is 79,912. Summing the unknown 27 terms gives $w(1458-w)-79912$. Each is between zero and $w$. After subtracting $27\cdot56$, this gives

$$
-1512\le c(1346-c)-2912\le27c.
$$

The lower bound excludes $c=0,1$. The polynomial $c(1319-c)-2912$ is concave and positive at both ends of $[3,673]$, so the upper bound excludes that interval. Thus $w=58$. The folded count at displacement $d$ is $F(d)=A(d)+A(729-d)$. For $14\le d\le715$ both terms equal two. Subtracting all 702 oriented long counts from $58^2$ gives $K=556$ for the ordered count at distances up to thirteen.

Use consecutive indices when assigning a folded interval to the two binary layers. At a fixed alignment between separated blocks, same- and opposite-layer counts spend the two budgets $A(d)$ and $A(729-d)$, each at most two. Exchanging both layers in one block interchanges these cross tests. Within a block the short same-layer budget is $A(d)=30-4\min(d,7)$. Sites of occupancy $u,v$ force $(u+v-2)_+$ in both layer relations before counting pairs between two singletons. At a long lag with folded count four, the opposite-layer count is two. This gives the parity equation used in the search, with integer same- and opposite-layer budgets still checked after the assignments.

For two fourteen-site windows with thirteen or more intervening sites in each direction, all 27 cross coefficients use long lags. Their sum is the product of the masses. In `separated-pairs.rs`, at depth $r$ the outside-in assignment has determined $2r$ coefficients, and the sum of the rest is at most $4(27-2r)$. At every depth check the completed coefficients, the corresponding internal short-lag forced overlaps, and the remaining mass capacity. At depth seven check the middle thirteen coefficients and the remaining short-lag overlaps. For $(16,5)$ also check the joint binary assignments. The folded $(15,6)$ check visits 25,780 complete candidates and finds none compatible. The joint $(16,5)$ check visits 261,008 complete candidates and finds none compatible. Deleting copies can only decrease the tested counts. Thus a window separated from an anchor of mass fifteen has mass at most five. When the anchor has mass sixteen it has mass at most four.

## Counting the exterior

Slide a maximum window to its first occupied site. It loses no copies and gains none by maximality. Reflect and slide if necessary to select the smaller pair of masks of the occupied span in the two orientations. Enumerate the thirteen sites at each end of this anchor and recheck the joined forty-site block. The exterior is a line for distances at most 26 because the other route crosses forty sites. Every exterior fourteen-site window is separated from the anchor. Write $M$ for the anchor mass and $h$ for the exterior cap, initially five when $M=15$ and four when $M=16$.

Let $N$ be the exterior mass and $K_B$ the fixed block's ordered near count. At an exterior copy $i$, let $q_i$ count its exterior neighborhood of radius thirteen, $r_i$ be the maximum mass in its intervals of at most fourteen sites, and $t_i$ count the neighborhood's pairs at distances 14–26. An interval missing the center lies to one side and has its far endpoint within thirteen sites of the center. Extend it within the exterior line to a fourteen-site window containing the center. With $e=q_i-r_i$, rank gaps at least $r_i$ produce $t_i\ge e(e+1)/2$. At integer slope $s$ the excess over $s e-\binom{s}{2}$ is at least $(e-s)(e-s+1)/2$. The first three copies at either end satisfy $e\le0,1,2$ respectively by taking the inward half-window. These triples are disjoint because a forty-site block of mass $M+e'$ requires $e'(e'+1)/2\le4(40-14)$, leaving $N\ge29$. At slopes $1,2,3,4$ the two ends save $0,2,8,20$.

For a pair at distance $d$ in $[14,26]$, its exterior centers and one endpoint fit in fourteen sites, so each unit of folded pair weight has at most $a_d=\min(h-1,2(27-d))$ exterior centers. Subtract the fixed block's count $F_B(d)$ from four to obtain the residual budget. Deduct mixed pairs at that same coefficient. A copy in an exterior end strip contributes twice its near block interaction to $K$. The code maximizes each end's slope score. It uses caps from individual sites in the first bound and complete block-plus-strip lifts in the mass-sixteen refinement. Independent maxima for the two strips relax the joint constraints.

The short-leg refinement can replace a distance's center charge by $27-d$ possible sites per pair unit plus the allowance for doubled centers. An extra copy at a doubled center uses both short-leg budgets. For unequal leg lengths $p,q$ the two charged edges identify the center, so the additional weight is bounded by the product of the remaining budgets. At a repeated edge the two centers are doubled, exhausting that edge's lag budget and forcing the two other endpoints to be single. The weight is at most four, which again fits the product bound. An equal-leg doubled midpoint consumes both units of its length, with single endpoints and at most one additional unit of weight. If this midpoint occurs, an unequal leg type sharing its length can only use this same center, with extra weight at most the other leg budget. Otherwise the allowance of one for the midpoint is unused. The shared calculation subtracts at most one for each such midpoint allowance. If two savings are charged to one unequal type, both short budgets were two and the allowance of four drops by at least two. For a separately charged distance the mixed-pair deduction is omitted. These estimates give

$$
sK\le s\left(K_B+\sum_i r_i\right)+\binom{s}{2}N
  +\text{center budget}+\text{end scores}-\text{end slack}.
$$

Take the smallest bound over the four slopes, dividing the numerator by the slope and rounding down. The search retains equality at 556.

## Maximum mass fifteen

For each surviving block, enumerate the compact shapes of mass-five exterior windows. Each shape begins at its first occupied site, keeps its original orientation, and fits in fourteen sites. Use one lift of the forty-site block and one lift of the shape. The sum of their internal same-layer counts at each short lag must fit the one budget at that lag. The central anchor and the shape are separated, so the two binary cross counts must each be at most two at every alignment.

If the shape has at least thirteen intervening sites from the forty-site block in both directions, apply the same separated cross test to the whole block. Otherwise unwrap the arc at the close end. In both orders, place the shape and the forty-site block with a gap of $0,\ldots,12$ sites between them. Try both relative exchanges of the shape's layers. On the union, test all positive same-layer counts and both long-lag channels. Its length is at most 66. The union includes every known pair for that placement and omits other pairs, so a budget failure excludes the placement. Every actual mass-five window therefore gives a shape retained by this test.

Of the 162,822 liftable candidates, 162,807 have no compatible shape. Every exterior fourteen-site window then has mass at most four. Recompute the whole rank bound with $h=4$, including its center allowance and its end scores. The greatest bound in this class is 554.

Fourteen other blocks have one compatible shape and one block has two. In all fifteen cases, the zero-alignment folded dot product of any two compatible shapes, allowing repeats, is greater than four. The two-shape block has occupied and doubled masks $(662691840,3145728)$. Its shapes have masks $(11267,0)$ and $(11265,1)$, with mutual dot product five. If two compact starts had exterior line distance at least 27, their width-fourteen shapes would be separated. The opposite route around the circle can include a short gap between starts only if it crosses the omitted block, which already has forty sites. Hence a separation of at least 27 would make their zero-alignment dot product part of a long folded count of four, a contradiction. The compact starts have diameter at most 26, so all their occupied sites fit in at most forty exterior sites. Three fourteen-site exterior windows cover them with total mass at most fifteen. Each center with rank five belongs to this covered set, since its rank window has mass five. Thus $\sum_i r_i\le4N+15$. Substituting this for $5N$ in the ordinary bound gives at most 539 across the fifteen cases. The blocks pruned at the initial stage have upper bound at most 555.

## Maximum mass sixteen

Checking the end strips and the shared short-lag budgets leaves 43 of the 92 liftable candidates. For these, test every mass-four window separated from the entire known block using one joint binary assignment. When no such window is possible, $r_i\le3$ outside the first and last 26 exterior sites. Four exterior fourteen-site windows cover those end strips, giving $\sum_i r_i\le3N+16$. This closes 42 cases.

The exceptional block has occupied and doubled masks $(301982208,1966080)$. Its unique compatible distant shape has singletons at sites $0,1,12,13$. Up to exchanging the two layers, the block has one lift and the four singletons lift to $\{0,1\}$ and $\{12,13\}$. Two occurrences at start distance at least 27 would produce four matches in one channel at their zero alignment, exceeding two. The far starts therefore have pairwise circular distance at most 26. Lift their starts within 26 of a reference start. The lifted diameter is at most 52, so it equals the circular distance of the endpoints and is at most 26. The complement's forty-site cut cannot split this cluster. Its windows lie in at most forty sites, of mass at most twelve by covering them with three exterior fourteen-site windows. Therefore $\sum_i r_i\le3N+28$. For this block $N=40$, $K_B=314$, the refined center allowance is 134, and both end scores at slope three are zero. The uniform rank sum $4N=160$ gives numerator 1668 and bound 556. Substituting the new rank sum 148 gives 544. Every block then falls below the required value 556.
