# The shortest three-point observation for a midpoint ambiguity

For a family of 28,770 calibrated endpoint words, two legal shortest clocks share the entire phase-resolved two-point law. The smallest span of any phase-resolved three-point Gram measurement that separates the two clocks is

$$2\min\{a+c,1458-2(a+c)\}\quad\text{microscopic ticks},\qquad
1\le a\le42,\quad 1\le c\le685.$$

It reaches 972 ticks exactly at $a+c=486$. The original pair has $(a,c)=(32,335)$ and needs 734 ticks. A measurement gives the joint distribution of the three signed Gram deficits, with starting phase fixed and starting tick uniform in that phase. Span is the last offset minus the first, in actual forward time. [Original pair](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#identical-pair-laws-can-hide-different-midpoint-words)

## Two executable clocks with the same pair law

Use the fixed two-endpoint edge of deficit $13/14$, with endpoint-to-midpoint deficit $1/2$ and distinct-midpoint deficit $4/7$. The coarse period is $p=2916$ and the half-period is $h=1458$. Write the first and second halves side by side, using constant pairs $00,11,10,01,00,10,01$ for respective widths

$$a,\ a,\ c,\ 686-c,\ 86-2a,\ 686-c,\ c.$$

These positive widths sum to $h$. The ten coarse crossing indices, where the next coarse bit differs, and two signed functions $G,D$ on them are as follows. Set both functions to zero off the listed sites. The two midpoint words are $G+D$ and $G-D$, with signs denoting the two different midpoint states.

| Site | Coarse index | $G$ | $D$ |
| --- | ---: | ---: | ---: |
| $A$ | $a-1$ | $-1$ | $0$ |
| $B$ | $2a+c-1$ | $0$ | $1$ |
| $C$ | $771$ | $-1$ | $0$ |
| $D_0$ | $1457-c$ | $0$ | $1$ |
| $E$ | $h+a-1$ | $1$ | $0$ |
| $F$ | $h+2a-1$ | $1$ | $0$ |
| $G_0$ | $h+2a+c-1$ | $0$ | $-1$ |
| $H$ | $2143+2a$ | $-1$ | $0$ |
| $I$ | $p-1-c$ | $0$ | $-1$ |
| $J$ | $p-1$ | $-1$ | $0$ |

The widths with unequal bits sum to 1372. The three antipodal crossing pairs are $(A,E),(B,G_0),(D_0,I)$. Two pairs have unequal starting endpoint bits and one has equal starting bits. The four singleton crossings have two equal and two unequal starting pairs. The antipodal pairs have opposite midpoint signs in both histories. In units of $1/14$, the change from the even-phase mean to the odd-phase mean sums to $2(7-6)+2(-5)+8=0$ over unordered antipodal pairs. Thus both phase means are $(13/14)(2\cdot1372/p)=637/729$ in both clocks, at the [same calibrated displacement and time step](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#preserving-the-reading-at-each-literal-chiral-half-step).

Each midpoint choice is implemented by one of the two literal orders of the commuting left and right factors. Apply the prime-tag construction in the preceding reference with the ten coarse runs and the chosen order at each crossing. The distinct run and midpoint tags and the strictly decreasing hold exponent within each run give a raw return after $2p$ distinct pre-step states. The ten crossings give twenty traversals and attain the [sharp traversal bound](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#the-minimum-number-of-native-traversals-does-not-select-a-history). A shorter coarse period would repeat a word a number of times dividing both $p$ and ten. This leaves only two copies, excluded by the singleton crossings. A microscopic period must preserve the odd-only midpoint sites and hence be even, so the microscopic word is primitive. The common coarse word has weight $1372+2a<h$, excluding equivalence by a shift and an endpoint exchange. Its primitivity fixes the phase origin, and the two midpoint words differ even up to midpoint exchange because $G$ and $D$ both have nonempty support.

For pair laws, identify each signed function with its Laurent polynomial modulo $X^p-1$. Write $U^*(X)=U(X^{-1})$ and put $R U=X^{1456+2a}U^*$. This reflection interchanges $B,D_0$ and $G_0,I$, so $RD=D$. On the support of $G$ it pairs $A$ with $E$ and $F$ with $J$, each with opposite signs. The other two terms give

$$G+RG=-(1+X^h)(X^{771}+X^{685+2a}),\qquad
D=(1-X^h)(X^{2a+c-1}+X^{1457-c}).$$

It follows that $D^*G+G^*D=X^{-(1456+2a)}D(G+RG)=0$. Hence $G+D$ and $G-D$ have identical circular autocorrelations. At a fixed odd-to-odd lag, the number of unlike midpoint pairs is half the difference between the common crossing-pair count and this autocorrelation. The shared coarse word and crossing locations determine all remaining deficit counts, since both midpoints have the same deficit to either endpoint. This proves the equality at every lag, separately in the two phases. The mixed three-point statistic of the endpoint reconstruction also agrees, because it depends only on the endpoint word and crossing indicator. [Endpoint reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#reconstructing-the-signed-clock-from-ordered-gram-laws)

## The exact span

Put $x=a+c$, $u=772-2a-c$, $v=686-c$, and $y=u+v=1458-2x$. The clockwise gaps between the ten successive crossings, starting at $A$, are

$$x,u,v,x,a,c,v,u,c,a.$$

The shortest arc containing three distinct crossings has length equal to the minimum of the ten sums of consecutive gaps. These sums are $x+u,y,v+x,x+a,x,c+v,y,u+c,x,a+x$. Since $1\le a\le42$, the two entries $c+v=686$ and $u+c=772-2a\ge688$ exceed $\min(x,y)\le486$. All entries other than $x,y$ therefore exceed the minimum. No nonconsecutive triple can attain the minimum, since an arc spanning more gaps contains a shorter consecutive triple.

Below microscopic span $2\min(x,y)$, every launch has at most two observed midpoints. With zero or one midpoint, all deficits follow from the common endpoint word and crossing support. For two midpoints, the only possible difference is their own inequality bit. If the third observation is at an even tick, it is always an endpoint. If it is at an odd tick, it must be a hold whenever the selected two ticks are midpoints, because the span permits no three midpoints. With two midpoints, both deficits to the remaining endpoint are $1/2$, independent of its endpoint label. Thus the common pair law fixes the two-midpoint contributions for each of the three roles of the remaining observation. Repeated offsets reduce to a pair law. This proves equality of the full three-point laws at every smaller span, including for mixed parities.

At the minimal span, count all-midpoint launches and, among them, the unequal pairs at the three ordered position pairs $(1,2),(1,3),(2,3)$. These are events in the odd-phase Gram histogram, since all three deficits are in $\{0,4/7\}$ precisely for all-midpoint launches or for three equal endpoints. Requiring the tested pair to have deficit $4/7$ excludes the endpoint case. For signs $G+D$ and $G-D$, the difference of inequality indicators for two sites $i,j$ is $-(G_iD_j+D_iG_j)$. The possible clockwise triples at equality and their contributions to this difference, in the stated pair order, are

| Triple | Middle offset, span in coarse ticks | Difference |
| --- | --- | --- |
| $E,F,G_0$ | $(a,x)$ | $(0,1,1)$ |
| $I,J,A$ | $(c,x)$ | $(-1,-1,0)$ |
| $B,C,D_0$ | $(u,y)$ | $(1,0,1)$ |
| $G_0,H,I$ | $(v,y)$ | $(-1,0,-1)$ |

If $x<y$, the first two rows supply a nonzero difference, including at $a=c$ where their sum is $(-1,0,1)$. If $y<x$, the last two rows have different offsets because $u-v=86-2a>0$. At $x=y=486$, the four offsets $a,v=200+a,u=286-a,c=486-a$ are distinct in the given range. One rule works throughout the family. Count launches with all three states midpoints and the second and third different, using microscopic offsets $(0,2a,2x)$ when $x\le y$ and $(0,2v,2y)$ when $y<x$. The count differences are respectively $+1$ and $-1$. Finally $x$ and $1458-2x$ meet at 486, with one increasing and the other decreasing. Exactly the 42 pairs $c=486-a$ attain the largest minimum.

## Finite replay

The Rust replay independently constructs the ten sites from the seven binary blocks and checks the span against all clockwise three-site placements for each of the 28,770 parameter pairs. For each fixed endpoint word it also enumerates the 64 calibrated midpoint assignments modulo global midpoint exchange. The three antipodal inequalities give the complete assignment condition as in the [six-reading proof](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#recovering-ten-crossing-midpoints-with-six-pair-readings). In every case exactly the two displayed assignments have the same complete pair law as $G+D$. Thus once the endpoint word and this pair law are known, the separating observation resolves the entire remaining ambiguity in the calibrated class for these data.

The equality witness $(a,c)=(32,454)$ has right-first crossings $1489,2207,2915$ in the first clock and $517,1003,1489,1975,2207,2461,2915$ in the second, with left-first at every other crossing. Running both lists through `verify_chiral_return_clock` in the original Rust replay gives 5832 distinct raw states and an exact return for each clock, equal full pair laws, and counts 1 and 0 at offsets $(0,64,972)$ for the event above. [Prime-tag execution and full pair-law comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibration-replay.rs#L1396)

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O midpoint-span-replay.rs -o /tmp/midpoint-span-replay
/tmp/midpoint-span-replay
```
