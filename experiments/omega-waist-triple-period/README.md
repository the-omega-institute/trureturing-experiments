# Clock periods from a mismatch plateau

For a legal reversible gate edge with a uniformly sampled clock phase, let $x_i$ indicate the chosen endpoint at tick $i$. The fraction of mismatched endpoints after a shift by $j$ is $q_j$. The expected edge deficit at that tick is $q_j$ times the fixed deficit for unequal endpoints. Test the target
$$
q_j^\star=\frac{2(14\min(j,1)+2\min(j,7))}{729}.
$$
This is the gate-edge replay question in [Appendix A](https://github.com/the-omega-institute/trureturing-books/blob/9ac9d9446d6392437b4241f6582e1f6e8901f5cf/books/omega-unification/en/appendix-a-native-rh-waist-period-certificates.md#sec-waist-lag-717-folded-rank). Assume a binary cycle of length $N=2187$. Complement if needed so that the number $w$ of ones is at most $1093$. Write $w=84+c$ and $A_j=\sum_i x_i x_{i+j}$ with indices modulo $N$. Matching through $s$ means $q_j=q_j^\star$ for $0\le j\le s$. For $s\ge7$ the identity $q_j=2(w-A_j)/N$ gives $c=A_7\ge0$ and
$$
A_j=c+6(7-j)_+ \qquad (1\le j\le s).
$$

**Unknown period.** Match through lag $1044$ on any binary clock shorter than $3645$ ticks and only $2916$ ticks remain possible. [The next two readings](#two-more-measurements-with-unknown-period) force a mismatch above the plateau and exclude this remaining length at $1046$. The argument is independent of the threefold exclusion.

**At length 2187.** Matching through $724$ forces $w=88$. Among the next $23$ lags the positive excess of mismatch over $56/729$ must sum to at least $4/2187$. In particular no word of this length matches through $747$. Any word matching through $746$ must contain at least $116$ consecutive copies of its majority symbol. The mismatch fraction stays above the plateau for the next $22$ lags, starting at no less than $172/2187$ at lag $747$. At least $19$ of the $22$ mismatches attain the weight-$88$ maximum.

The intermediate bounds depend only on the original prefix and the same test of excess. Write $H_{s,m}=\sum_{j=s+1}^m(c-A_j)_+$, so that $2H_{s,m}/N$ counts the total positive excess for $s\ge7$. Each contributing lag adds at most $c$ units to $H_{s,m}$.

| Match through $s$ | Necessary $w$ | $m$ | $w$ tested | Lower bound on $H_{s,m}$ | At least this many rises |
|---:|---:|---:|---:|---:|---:|
| 363 | 87–92 | 453 | 91 | 13 | 2 |
| 363 | 87–92 | 453 | 92 | 232 | 29 |
| 453 | 87–90 | 724 | 89 | 203 | 41 |
| 453 | 87–90 | 724 | 90 | 598 | 100 |
| 724 | 88 | 747 | 88 | 2 | 1 |

The [original window weight analysis](../ch39-omega-research/replay/waist-original-window-word-weights.md) already gave $87$ through $92$ at $363$. Here the first step is rederived so that the later tests can be replayed independently. Each row gives a necessary condition for the indicated observations. Existence through $363$, $453$ or $724$ at length $2187$ remains open.

## Why the weight settles at 88

Take a window of $m+1$ consecutive bits and count each endpoint twice. Its integer total $Y_i$ at start $i$ has coefficient sum $Q=m+3$. Under agreement to $m$,
$$
\sum_iY_i=wQ,\qquad \sum_iY_i^2=cQ^2+336(Q-1).
$$
Indeed, after removing the constant $c$ the lag costs are $84$ at zero and $6(7-j)_+$ on each side. The plain window contributes $336(m+1)-672$. Each endpoint row sums to $210$ and the two endpoints have zero residual mutual cost, giving another $4\cdot210+2\cdot84$. These computations need $7\le m\le1093$.

Now $\sum_i(Y_i-r)(Y_i-r-1)\ge0$ for every integer $r$. At $(m,r)=(363,14)$ the required sum at $c=2$ is $-62982$. This expression increases with $c$ since $Q>2r+1$, excluding $c=0,1$ too.

For an upper limit, count the ordered overlaps outside the observations. Reflection, the odd length and $\sum_j A_j=w^2$ give
$$
U_m=2\sum_{j=m+1}^{1093}A_j=6720-(2m-167)c+c^2.
$$
The half-count $w-A_j$ is subadditive by the Hamming triangle inequality. Each distance at most $1093$ is a sum of at most four distances at most $363$, so $A_j\ge(c-252)_+$. At $m=363$ the bound $U_m\ge1460(c-252)_+$ fails for $13\le c\le1009$. At $453$ and $724$ nonnegativity of $U_m$ leaves at most $9$ and $5$ respectively among $0\le c\le12$.

## The last light weight

At $m=724$ the doubled-end window at $c=3$ still has slack $174$. We now show that a word of this weight agreeing through $723$ would need $A_{724}\ge4$. Thus the mismatch at $724$ would have to **fall** below the plateau. This argument uses the two ends of a moving window together.

Assume $w=87$ and $d=A_{724}-3\le0$. Write
$$
e_i=29-\sum_{j=0}^{724}x_{i+j}.
$$
The ordinary length-$725$ bit count gives $\sum_i e_i=348$ and $\sum_i e_i^2=720+2d$. Every term $e_i(e_i-1)$ is a nonnegative integer and their sum is at most $372$. Hence $-18\le e_i\le19$.

At phase $i$ let $a_j=x_{i+j}$ and $b_j=x_{i+725+j}$ for $0\le j\le5$. Encode each of these two blocks as $X,Y$ respectively, with bit zero earliest. Use the 64 entries of the fixed integer array $G$ at the head of the six-bit test in the replay, indexed from zero. Define the score
$$
\begin{aligned}
F={}&G[X]-G[Y]-1504b_0-82a_0a_1+74b_0b_2+430b_0b_3+342b_0b_4+540a_0a_5\\
&+b_0(-2010a_1-2180a_2-1428a_3-636a_4-656a_5)\\
&+1276a_0b_0-768a_0b_1+e_i(-59-182a_0+2044b_0-768b_1-38a_4+178a_5).
\end{aligned}
$$
To see why no unknown overlap occurs in the sum, let $\Sigma$ sum over the initial phase. The two six-bit blocks have the same histogram. For $j=1,\ldots,5$, $\Sigma b_0a_j=A_{725-j}$. Expanding the interior terms gives
$$
(\Sigma e_i a_0,\Sigma e_i a_4,\Sigma e_i a_5)=(138-d,30,18).
$$
In the exterior terms cancel the unobserved distances first. For $r=0,1$,
$$
\Sigma\left(e_i b_r+a_0\sum_{j=0}^r b_j\right)
=29\cdot87-\sum_{j=r+1}^{724}A_j.
$$
The two values are $225-d$ and $264-d$. Their coefficients $2044,-768$ reproduce both cross terms in $F$. Hence $\Sigma F=88122-3104d$ and
$$
\Sigma(119 e_i^2-F)=-2442+3342d<0.
$$

The following finite inequality contradicts the sign. Each possible $(e,X,Y)$ in the stated ranges with $e'=e+a_0-b_0$ still in range gives an edge
$$
(e,X\bmod32,Y\bmod32)\longrightarrow
(e',\lfloor X/2\rfloor,\lfloor Y/2\rfloor)
$$
of cost $119e^2-F$. The new first coordinate follows from sliding the window by one. Every word in question therefore gives a closed walk. Start with zero potential on the $38912$ states. For $27$ synchronous passes, replace each potential by the minimum of its old value and all old incoming predecessor values plus their edge costs. The replay verifies on all $153600$ edges that cost plus start potential minus end potential is nonnegative, with $15715$ equalities. Summing around the walk cancels the potentials. This rules out $d\le0$.

For this calculation both the local score and the finite inequalities matter. A change from a pair of $b$ bits to the corresponding pair of $a$ bits would preserve the total over a cycle but could change an individual edge cost.

## Four finite frequency tests

For $j$ modulo $N$, put $d=\min(j,N-j)$ after reduction. Use the integer table
$$
y_0=10^{12},\quad
y_i=\left\lfloor\frac{y_{i-1}(710d)^2}{(113N)^2(2i)(2i-1)}\right\rfloor
\quad(1\le i\le8),\qquad
T_j=\left\lfloor10^{-6}\sum_{i=0}^8(-1)^iy_i\right\rfloor .
$$
Then $|T_j-10^6\cos(2\pi j/N)|<2$. Indeed $0<355/113-\pi<3\cdot10^{-7}$ by the alternating series for $16\arctan(1/5)-4\arctan(1/239)$ with six and seven terms in the first series and three and four in the second. The cosine remainder is at most $(355/113)^{18}/18!<1.4\cdot10^{-7}$. All multipliers are below five, so internal floors cost at most $10^{-12}\sum_{i=0}^7(8-i)5^i<1.3\cdot10^{-7}$ before the final floor.

For each row below let $h_j=\sum_k b_k T_{kj\bmod N}$ with positive weights given by the listed pairs. The exact cosine version yields a sum of nonnegative terms $b_k|\sum_s x_s e^{2\pi i ks/N}|^2$ upon summing against $A$. Thus $0\le\sum_{j=0}^{N-1} h_j A_j + 2w^2\sum_k b_k$. Let
$$
M=\max_{m<j\le1093}h_j,\qquad
B_m(c)=wh_0+2\sum_{j=1}^m h_j(c+6(7-j)_+)+M U_m+2w^2\sum_k b_k .
$$
With exact agreement through $m$, nonnegative tail counts require $B_m(c)\ge0$. The first three rows give strictly negative values for all indicated $c$, ruling them out. The final column gives the value for the least $c$ in that row.

| $m$ | $c$ | $(k,b_k)$ | $B_m$ at lower endpoint |
|---:|---:|---|---:|
| 363 | 9–12 | $(3,2529),(4,3624),(5,1888),(6,1959)$ | $-75081860826$ |
| 453 | 7–9 | $(3,5101),(4,2585),(5,2314)$ | $-197861312542$ |
| 724 | 5 | $(2,1)$ | $-808225036$ |
| 747 | 4 | $(2,521953),(5,239455),(8,130752),(11,67263),(14,29264),(17,8878),(22,1507),(27,502),(32,225),(37,136),(40,66)$ | $-2090092223320$ |

Together the two window tests, the missing mass and the first three rows yield the weight restrictions. The fourth row explains why weight $88$ cannot track the plateau through $747$.

## A price for each missed overlap

For observations through $s<m$, keep $U_m$ as the predicted remaining mass. The actual remaining mass is $U_m+2\sum_{j=s+1}^m(c-A_j)$. Substitution into the same bound gives
$$
0\le B_m(c)+2\sum_{j=s+1}^m(M-h_j)(c-A_j).
$$
In the five charged intervals the prices $p_j=2(M-h_j)$ are all strictly positive. Thus $\sum p_j(c-A_j)_+\ge-B_m(c)$. List each price $c$ times and sort the list in decreasing order. Any deficit of $H$ units can pay at most the sum of the first $H$ entries, because one lag supplies at most $c$ units. The first prefix whose sum reaches the gap gives the lower bound in the table. Its ceiling after division by $c$ gives the lag bound. For the last interval the largest price $D$ already suffices, since
$$
D=1821879991570,\qquad -B_{747}(4)=2090092223320>D.
$$
This forces at least two units. For the first table the replay checks every price sign, the five sorted prefixes and the weight exclusions.

## What the last surviving prefix would look like

Suppose the observations agree through $746$. This assumption forces $w=88$. It predicts both the next readings and a long run in the word itself. It does not supply a word matching that far.

**Twenty-two readings.** For any of the kernels above, take $m=746$ and set $D_t=2(M-h_{746+t})$ for $1\le t\le347$. The known prefix accounts for $3110$ of the $3828$ unordered pairs, leaving $718$. Each unordered pair beyond the observed range has a unique orientation of length at most $1093$. Keeping its actual overlap rather than charging it at the peak gives
$$
\sum_{t=1}^{347} D_t A_{746+t}\le B_{746}(4).
$$
For the row labeled $747$, recomputing the peak after $746$ gives a budget of $3084994549904$. The smallest prices in the first $11$ and first $22$ positions are $1040425172490$ and $775681103868$. Thus the first eleven overlaps sum to at most two and all twenty-two sum to at most three. Every mismatch fraction from lag $747$ through $768$ reaches at least $170/2187$ and at least nineteen equal $176/2187$, the largest possible value at this weight. The sum of the excesses above $56/729$ is at least $2(4\cdot22-3)/2187=170/2187$.

**Where to look for a long run.** Write $S$ for the support of the rarer bit. A gap of length $g$ is the clockwise distance between consecutive sites of $S$. For each $x\in S$, bracket $x+746$ by consecutive sites $a\le x+746<b$ in a lift of the cycle. In the opposite direction bracket $x-746$ by $a<x-746\le b$. If the translated site is occupied, the forward probe uses the following gap and the backward probe uses the preceding gap. Count the resulting $176$ probes with multiplicity. At least one lands in a gap of length at least $117$, forcing at least $116$ consecutive occurrences of the other bit. The count below refers to probes, so several may use the same gap.

Use the same cosine table with the following frequency and weight pairs
$$
(2,6832852),(5,2534298),(8,878762),(11,183783),(20,10343),
(25,5344),(32,3354),(35,2302),(40,417).
$$
Now $B_{746}(4)=304202233146128$ and $D_t$ decreases through $116$. For each row let $n$ count probes in gaps longer than $G$. Put $p=D_T$, $C=4\sum_{j=T+1}^G(p-D_j)$ and $Q=2p-D_h$.

| $G$ | $T$ | $h$ | Lower bound on $n$ |
|---:|---:|---:|---:|
| 97 | 76 | 97 | 49 |
| 110 | 80 | 110 | 18 |
| 116 | 82 | 113 | 1 |

Keep the $176-n$ probes in gaps of length $g\le G$. In the forward direction the prefix pair goes from $x$ to $a$ and the tail pair from $x$ to $b$. In the backward direction they go from $b$ to $x$ and from $a$ to $x$. Their lengths are $746-r$ and $746+t$ with $r\ge0$, $t\ge1$ and $r+t=g$. Each pair identifies its probe within either direction. Both lengths are below half the cycle.

Assign a charge $\min(p,D_t)$ to each kept probe. Two adjustments let the same spectral budget pay these charges.

1. The discount from $p$ is $(p-D_t)_+$. For each distinct prefix pair take one copy, preferring the backward one. At each $r$ there are at most four distinct pairs since $A_{746-r}=4$. As $t\le G-r$, these discounts total at most $C$. If a prefix pair is used twice, assign its extra forward discount to the gap after its right endpoint. This gap has length $g$ and receives at most $(p-D_g)_+$. Such assignments are distinct because the right endpoint is the backward probe's anchor.
2. A tail pair used once pays its charge from $D_t$. If used twice, its shortfall is $(2\min(p,D_t)-D_t)_+$. Assign it to the gap after the pair's start. These starts are distinct because each is the forward anchor. By the backward bracketing, the length $g$ of this gap satisfies $t\le g$. The shortfall is at most $(2p-D_g)_+$ when $g<T$, and at most $p$ otherwise.

The combined charge to a gap is at most $(2p-D_g)_+$. For $g<T$ the extra prefix discount is zero. For $g\ge T$ it is at most $p-D_g$ and the tail shortfall is at most $p$. Only kept gaps receive assignments. For each row, $Q>0$ and direct comparison for $1\le g\le G$ gives
$$
(h-2)(2p-D_g)_+\le Q(g-2)_+ .
$$
There are $88$ gaps summing to $2187$, and exactly $A_1=40$ have length one. Hence $\sum_g(g-2)_+=2187-176+40=2051$, counting every gap. Together the two adjustments give
$$
(h-2)\big((176-n)p-C-B_{746}(4)\big)\le2051Q .
$$
Substituting one less than each stated lower bound violates this inequality. The two orientations share a single budget throughout.

## From word length to clock period

The lag-one fraction implies $729\mid L$ for any period $L$, since the number of changes in either direction is $16L/729$. Length $729$ fails at lag $729$, where the cyclic mismatch vanishes. At length $1458$, agreement through $729$ and reflection fix the full sum of mismatch half-counts at
$$
1457\cdot56-2\cdot4\sum_{j=1}^6(7-j)=81424.
$$
Counting across all shifts gives $v(1458-v)$ for the smaller symbol count $v$. This is increasing for $0\le v\le729$ and the values at $58,59$ straddle $81424$ strictly. This excludes the doubled length at this horizon without needing the earlier cutoff at $717$ in the appendix. Consequently agreement through $747$ requires at least $2916$ ticks. The test gives a sufficient horizon and leaves the first decisive horizon open.

## Two more measurements with unknown period

How far can the same two endpoints reproduce the data when the length is unknown? Fix a single binary cycle of length $L<3645$. Take the starting phase uniform and assume agreement through $1044$. It must have length $2916$ and minority count $117$. Count overlaps of the minority sites. The next two readings obey
$$
A_{1045}+A_{1046}\le6,\qquad
q_{1045}+q_{1046}\ge\frac{456}{2916}.
$$
At least one mismatch fraction therefore reaches $228/2916$ against a target of $224/2916$. If either fraction equals the target, the other is at least $232/2916$. On a fixed reversible edge with unequal-endpoint deficit $\Delta>0$, multiply these fractions by $\Delta$ to recover mean deficits. The larger of the two mean deficits therefore exceeds the target by at least $\Delta/729$. Agreement through $1046$ thus requires **at least $3645$ ticks**. This test gives no construction through $1044$ and leaves the first exclusion at length $2916$ open.

**Reduce the length and weight.** This argument works directly with the mismatch data. Let $L$ be any positive word length. At lag one each direction accounts for $16L/729$ changes, hence $L=729r$ for a positive integer $r$. The case $r=1$ has zero mismatch at lag $729$. For $2\le r\le4$, complement if needed and write $w=28r+c\le L/2$. Since $q_j=2(w-A_j)/L$, we have $c=A_7\ge0$ and
$$
A_j=c+2r(7-j)_+\quad (1\le j\le1044).
$$
Let $Z_i$ count minority bits in the $729$ positions beginning at $i$. Summing over all $L$ starts gives
$$
\sum_i Z_i=729w,\qquad
\sum_i Z_i^2=729^2c+112r\cdot729-224r .
$$
The residual diagonal contributes $28r\cdot729$ and the six short lags contribute $4r\sum_{j=1}^6(729-j)(7-j)$. Centering the count at $29$ gives $\sum_i(Z_i-29)^2=729(729-58)(c-r)-224r$. Its nonnegativity forces $c\ge r+1$.

Only charge distinct reflected lags. With $s=\min(1044,\lfloor(L-1)/2\rfloor)$ the remaining ordered mass is
$$
R=w(w-1)-84r-2sc\ge0.
$$
For even $L$ the remaining mass includes the diameter just once. The quadratic is convex in $c$. At $c=r+1$ and $c=\lfloor L/2\rfloor-28r$ it gives $(-1114,-449344)$ for $r=2$ and $(-948,-913488)$ for $r=3$. For $r=4$ the values at $7,1346$ are $-910,-686478$. Thus only $L=2916$ with $c=5,6$ survives these counts.

**Price both measurements together.** Recompute the cosine table at $L=2916$ by replacing $N$ by $L$ throughout the recurrence. The same error estimate holds at the diameter too. Form $h$ as above with the following frequencies and weights
$$
(2,11030),(5,4850),(8,2381),(11,920),(16,360),
(19,275),(22,120),(27,40),(30,20),(35,5).
$$
Reserve lags $1045$ and $1046$ for direct measurement. Put $M=\max_{1047\le j\le1458} h_j$ and $D_j=2(M-h_j)$ at the two reserved lags. Charge only the remaining overlaps at the peak. The squared moduli give a lower bound of zero after adding an error allowance $2w^2\sum_k b_k$. Subtracting the two reserved contributions from $MR$ at their respective prices gives
$$
D_{1045}A_{1045}+D_{1046}A_{1046}
\le w h_0+2\sum_{j=1}^{1044}h_j(c+8(7-j)_+)+M R+40002w^2 .
$$
Here the weights sum to $20001$. The diameter has no reflected partner and contributes $h_{1458}A_{1458}\le M A_{1458}$. The peak is $7824721330$ at lag $1200$. The prices are $D_{1045}=12533984410$ and $D_{1046}=12204748480$.

| $c$ | $R$ | Right side |
|---:|---:|---:|
| 5 | 2796 | $84988387302$ |
| 6 | 942 | $-20571756388980$ |

Both prices are positive, excluding $c=6$. Seven units at the cheaper price cost $85433239360$, exceeding the remaining budget by $444852058$. Hence if one of the two lags has its prescribed five overlaps, the other has at most one. Substituting $q_j=2(117-A_j)/2916$ gives the stated readings.

## Fewer observations with an antipodal reading

Under the same uniform-phase and fixed-edge assumptions, agreement at lags $1$ through $809$ and at lag $1458$ still forces $L\ge3645$. This uses 810 positive-lag readings, 236 fewer than the consecutive test, with a later final measurement. If $L<3645$ and the consecutive prefix matches, the length is $2916$, the minority weight is $117$, and the antipodal reading differs from $56/729$ by at least $1/1458$.

For a short candidate write $L=729r$ and $w=28r+c$ as in the preceding calculation. The lag-$729$ observation excludes $r=1$. The centered 729-site count requires $c\ge r+1$. With $m=809$ and $s=\min(m,\lfloor(L-1)/2\rfloor)$, the same pair count requires $w(w-1)-84r-2sc\ge0$. Checking the bounded range $r+1\le c\le\lfloor L/2\rfloor-28r$ gives exactly $(r,c)=(3,4),(4,5),(4,6),(4,7),(4,8)$. The triple-period frequency test at lag $747$ excludes $(3,4)$.

For $L=2916$, set $h_j=\sum_k b_kT_{kj\bmod L}$ using the following positive weights.
$$
\begin{aligned}
&(2,368597),(3,278750),(6,142964),(7,113322),(10,48549),(11,33679),\\
&(14,5286),(17,2496),(20,3222),(21,2540),(24,435),(27,161).
\end{aligned}
$$
Take $M=\max_{810\le j\le1458}h_j=138212519422$ and $R=w(w-1)-336-1618c$. The diameter contributes once to $R$. The weighted sum of squared Fourier moduli and the two-unit table error bound require
$$
0\le wh_0+2\sum_{j=1}^{809}h_j\big(c+8(7-j)_+\big)+MR+2w^2\sum_k b_k.
$$
The right side is $-308209081504$ for $c=6$, $-352665282217360$ for $c=7$, and $-704745926314368$ for $c=8$. Only $c=5$ survives. At the diameter $i\mapsto i+1458$ is a fixed-point-free involution. Every overlapping pair is counted twice, so $A_{1458}$ is even. The target would require $A_{1458}=117-112=5$. The mismatch must differ from the target by at least $2/2916$.

For measured errors $e_j=|q_j-q_j^\star|$, the same conclusion holds if
$$
\max(e_6,e_7)<\frac{28}{729\cdot3281},\qquad
\max_{1\le j\le809}e_j<\frac1{1458},\qquad
e_{1458}<\frac1{1458}.
$$
Here the first two conditions use the same integrality argument as for the consecutive test. For $L<3645$, write $a=729Lq_6/2-26L$ and $b=729Lq_7/2-28L$. Both are integers of absolute value below $14L/3281<16$, and $13b-14a$ is a multiple of $729$ of absolute value below $432$. Hence $(a,b)=(13d,14d)$, with $|d|\le1$ and $d\equiv-2L\pmod{729}$. If $d\ne0$, the first tolerance requires $6564\le 2L\le7288$, which contains no integer congruent to $1$ or $-1$ modulo $729$. Thus $729\mid L$. The $2/L$ grid then forces exact agreement through $809$, and the last tolerance contradicts the antipodal discrepancy. For a fixed positive unequal-endpoint deficit $\Delta$, multiply each tolerance by $\Delta$ when measuring phase-averaged deficit.

## What the Fourier test leaves possible at lag 1045

There is a symmetric rational array $A$ of period $2916$ with $A_0=117$, $\sum_j A_j=117^2$, $0\le A_j\le117$, and $A_{1458}=2$. The sums over even and odd lags are $59^2+58^2$ and $2\cdot59\cdot58$, respectively, giving exactly the autocorrelation of the occupancy vector $(59,58)$ modulo two. It has the prescribed entries $A_j=5+8(7-j)_+$ for all $1\le j\le1045$. Its full discrete Fourier spectrum is strictly positive, and the corresponding half-mismatches $117-A_j$ obey the cyclic triangle inequalities.

The file [relaxed-tail.txt](relaxed-tail.txt) gives $2000 A_j$ at lags $1046$ through $1458$, inclusive. Fill in the prefix and reflect the other entries. For frequency $k$, let $B_j=2000A_j$ and $U=\sum_j B_j$. The true cosine sum is bounded below by
$$
\sum_{j=0}^{2915}B_j\cos(2\pi kj/2916)
\ \ge\ 10^{-6}\left(\sum_j B_jT_{kj\bmod2916}-2U\right).
$$
Integer evaluation over all frequencies gives minimum numerator $817609042$ at $k=1243$ and its reflection. Thus the transform of $A$ is at least $817609042/(2000\cdot10^6)$. For the triangle inequalities it suffices to check all pairs with a distance at most six from zero, since any two longer half-mismatches already sum to at least $117$. The replay checks both facts directly. The spectrum also gives a real cyclic autocorrelation by taking a real inverse Fourier transform of the conjugate-symmetric square roots.

The tail contains nonintegral overlaps, so the array is a feasible point for the stated relaxation. Whether a single binary clock can match through lag $1045$ remains open. A proof of exclusion at that horizon must use information beyond the stated real-valued bounds, symmetry, mass, diameter constraint, modulo-two occupancy, triangle inequalities and Fourier positivity.

## Integer replay

Run from this directory with a current Rust compiler.

    rustc --edition=2024 -C overflow-checks=yes -D warnings replay.rs -o /tmp/waist-triple
    /tmp/waist-triple

The replay compiles with the checked-in rational tail and needs no runtime input or external dependencies. It counts the last two lags jointly at length $2916$, with a separate kernel for that length. It checks the endpoint graph, the weight exclusions, the spectral budgets, both tail caps, the three gap counts and the period lift with integer arithmetic. The analytic error estimate is given above.

## Random histories and common cycle length

A uniformly phased fixed binary word is different from choosing a word afresh for each history and then drawing its phase uniformly. Allow a finite probability law on words of a common length $n$; individual words may have smaller least periods. All lags use the same law, and the drawn word is fixed within one history.

For the prescribed target, the least common length under agreement through any integer $m\ge7$ is exactly $m+7$. In particular the dense and sparse schedules used above have least common lengths $1053$ and $816$ in this model.

Every such law gives $q_n=0$ and $q_j=q_{n-j}$. Thus $n\le m$ is impossible. If $m<n<m+7$, then $1\le n-m\le6$ and $q^*_{n-m}<q^*_m$, contrary to symmetry. For attainment let $n=m+7=7k+s$ with $0\le s<7$. With probability $617/729$, use a constant zero word. In the remaining case, with conditional probability $\alpha=n/(14k)$ partition the cycle into $k$ adjacent seven-site blocks and $s$ singleton blocks, giving each block an independent fair binary label. With conditional probability $1-\alpha$, give each site an independent fair label. Since $k\ge2$, $\alpha\le5/7$.

At any nonzero residue $j$ modulo $n$, write $d=\min(j\bmod n,-j\bmod n)$. The block scheme places both endpoints in the same block with probability $k(7-d)_+/n$. Distinct blocks have independent labels, so the mean mismatch is
$$
q_j=\frac{56}{729}\left(1-\frac{(7-d)_+}{14}\right)=q_d^\star .
$$
At residue zero it vanishes. For $1\le j\le m$, folding $j$ to $d$ preserves the target because $n-j\ge7$. At $m=809$, $1458\bmod816=642$ gives circular distance $174$, so the later observation matches too. This proves both minima and gives a finite law of the required legal schedules.

## Second moments of a retained word

Let $X_j$ be the uniform-phase mismatch fraction of the word drawn for a history at lag $j$. On one fixed reversible edge the mean deficit is $\Delta X_j$, with $\Delta>0$. If two independent uniform phases within the same word supply binary mismatch indicators $I_j^{(1)},I_j^{(2)}$, then
$$
\mathrm E[(I_j^{(1)}-q_j^\star)(I_j^{(2)}-q_j^\star)]
=\mathrm E[(X_j-q_j^\star)^2].
$$
This follows by conditioning on the word and using independence. In particular the covariance is $\operatorname{Var}(X_j)$, while the centered product also measures squared population bias. With exact mean agreement, the sum of these variances over either of the two observation schedules is at least $1/1458^2$ for every law at one fixed length $L<3645$.

To see this, each $X_j$ lies on the grid $2\mathbb Z/L$. Put $a_j=2\lfloor Lq_j^\star/2\rfloor/L$, $b_j=a_j+2/L$. The nonnegative polynomial $(X_j-a_j)(X_j-b_j)$ gives
$$
\operatorname{Var}(X_j)\ge(q_j^\star-a_j)(b_j-q_j^\star)
=\frac{4u_j(729-u_j)}{729^2L^2},\qquad u_j=(729Lq_j^\star/2)\bmod729 .
$$
Equality under exact mean agreement requires the distribution to be supported on the two surrounding grid points. At $729\mid L$ the short-period exclusion implies that on every history at least one lag differs by $2/L\ge1/1458$. The sum of squared errors is thus at least $1/1458^2$ even before expectation.

If $729\nmid L$, the plateau residue $u=28L\bmod729$ is nonzero. For $u\ne1,728$ each of the at least $804$ plateau lags contributes at least $2\cdot727$ to the sum of $u_j(729-u_j)$. For $u=1$ or $728$, since $28^{-1}\equiv703\pmod{729}$ the first six residues are $(313,261,209,157,105,53)$ or their reflections. Together with the plateau terms these give a sum at least $1137500$. The smaller of both case bounds is $1137500>(25/16)729^2$. Since $L<5\cdot729$ the stated squared threshold follows. Summing exact squared errors also handles varying lengths, by the robust sparse criterion: if $\epsilon_j$ is the sparse tolerance at lag $j$, then
$$
\sum_{j\in\{1,\ldots,809,1458\}}
\epsilon_j^{-2}\mathrm E[(X_j-q_j^\star)^2]\ge\mathbb P(L<3645).
$$
The same population law at all measured lags suffices, with no independence across lags. Independently resampling words for the two phase queries removes the between-word variance. With deficit measurements scale squared thresholds by $\Delta^2$.


## Sharp recovery from a retained endpoint record

Fix one reversible gate edge and label its two signed endpoints by bits. Record consecutive effective ticks, including the addresses of erased bits. Suppose a putative periodic completion has period at most $B\ge2$, with at most $e$ erroneous retained labels and at most $s$ erased labels. The actual period parameter, when there is a completion, need not be its least period. Let $h=2e+s+1$.

The least record length that always distinguishes the lag-mismatch profiles of two possible short completions is
$$
T^\star(B,e,s)=
\begin{cases}
2B-2,& e=s=0,\\
hB,& e+s>0.
\end{cases}
$$
The same lower bounds hold when the number of observations is fixed in advance but their tick addresses may be arbitrary. At the contiguous threshold there is at most one periodic endpoint sequence in the bounded class, so every conditional mismatch mean can be recovered exactly whenever the record has a short completion. For $B=3644$ the lengths are $7286$ clean slots, $7288$ slots with one erasure, and $10932$ slots with one mislabeled bit.

### Distances between different periodic sequences

Let the two periods be $p\ge q$, and write $g=\gcd(p,q)$. On a contiguous record of at least $p+q-g$ ticks, equality of the labels implies equality of the two entire periodic sequences. Here is the finite-word argument. If $p=q$, one period suffices. If $p>q$, a common prefix of length $T$ has periods $p,q$. Its first $T-q$ positions have periods $q,p-q$, since whenever both positions lie in that prefix the equality at distance $p-q$ follows by shifting by $p$ and back by $q$. As $T-q\ge p-g=q+(p-q)-g$, induction makes this shorter prefix $g$-periodic. Also $T-q\ge q$ because $p-q\ge g$. Copying each of the remaining $q$ entries back by $q$ extends $g$-periodicity to the whole record. The record contains at least one full period of each sequence, giving equality of their periodic extensions. This is the classical Fine–Wilf argument (N. J. Fine and H. S. Wilf, [Uniqueness theorems for periodic functions, 1965](https://doi.org/10.1090/S0002-9939-1965-0174934-9)).

For an integer $k\ge2$, every two distinct sequences of periods $p,q$ differ at least $k$ times on any $kp$ consecutive ticks. To prove it, start the index at the first tick. Each residue $i\in\{0,\ldots,p-1\}$ of the first sequence is compared with the second labels at $i,i+p,\ldots,i+(k-1)p$ modulo $q$. Divide the second residues into the orbits of translation by $p$, each of size $m=q/g$. From the first $q$ residues $i$ we get one comparison block from every possible start on each orbit.

It suffices to show a distance of at least two on $2p$ ticks and at least three on $3p$ ticks. Every integer $k\ge2$ is a sum of twos and threes, and the interval can then be partitioned into blocks of those lengths in multiples of $p$. If every orbit has constant labels, a first-residue label that differs in the periodic extensions contributes a discrepancy in each of its comparisons.

Otherwise consider a nonconstant orbit. For two comparisons, each start at a change of label gives at least one discrepancy, and there are at least two such starts. For three comparisons and orbit size at least three, a change between successive sites lies in two length-three blocks. Two distinct changes yield distinct two-start sets, whose union has at least three starts. For a nonconstant orbit of size two, both starts yield discrepancies. Since $p>q$ and $g$ divides $p-q$, the extra first-residue starts $q,\ldots,p-1$ cover each residue modulo $g$ at least once. This gives a third discrepancy on that orbit. The proof applies from any starting tick.

### Correction and equality cases

Two completions compatible with the damaged record can differ at at most $2e+s$ positions: at a retained differing position one of their labels must be wrong, and an erased position contributes at most one difference. The distance results give strict separation at the stated lengths.

For sharpness without label errors use periods $B$ and $B-1$, with one marked bit at residue $B-2$ in each period and all other bits zero. The first $2B-3$ ticks coincide. At lag one their mismatch fractions differ, since singleton marks have mismatch fractions $2/B$ and $2/(B-1)$ for $B\ge3$. For $B=2$ the length-one completion is constant, with mismatch fraction zero. For sharpness when $e+s>0$, use the all-zero sequence and a sequence of period $B$ whose unique marked residue is $B-1$. They differ at exactly $h-1=2e+s$ ticks of the first $hB-1$. Erase any $s$ of those ticks and split the remaining $2e$ disagreements into two sets of $e$, retaining one candidate's labels on the first set and the other's on the second. Both completions fit, and their lag-one fractions are $0$ and $2/B$.

These are also lower bounds on the number of observed slots at any addresses chosen in advance. In the damaged case fewer than $hB$ observations leave some residue modulo $B$ sampled at most $h-1$ times. Comparing the zero word with the word marked on that residue makes the same split possible within the upper budgets: erase at most $s$ differing positions and divide the at most $2e$ remaining disagreements as evenly as needed. In the clean case use the bipartite graph on the $B$ and $B-1$ residue sets with one edge per observed address. With fewer than $2B-2$ edges it is disconnected. If there is an edge, at least one side is split between components, since an edge joins the two sides. If there are no edges the side of size $B$ is split. Color a component so that one split side has both labels, and color all other components the other way. The resulting completions agree on the sampled addresses. If their entire lag profiles were equal, the profile of the length-$B$ word would vanish at lag $B-1$, and the other at lag $B$. Each word would then have both periods, hence both would be constant by coprimality. This contradicts the chosen split.

To decode when the data meet the threshold, try each period from $1$ through $B$. For each residue choose the majority of the retained labels there, and sum the minority counts. This is the least number of flips needed for that period. Return the first period with total at most $e$, or report that the record has no compatible short completion. At threshold any feasible candidate produces the same entire bounded periodic sequence. Conditional on the bounded model, its full period supplies the uniform-phase lag fractions exactly, including lags extending beyond the retained record. The next result treats one lost tick address when the original duration is known.

### Recovery after one unlocated deletion

Let $B\ge1$. From a binary history of period at most $B$ on a fixed reversible edge, retain the labels in order after deleting exactly one tick. The original duration $n\ge1$ is known. The least duration guaranteeing recovery of every uniform-phase lag-mismatch fraction is
$$
T(B)=
\begin{cases}
1,&B=1,\\
4,&B=2,\\
3B-1,&B\ge4\text{ even},\\
3B+1,&B\ge3\text{ odd}.
\end{cases}
$$
For $B\ge2$, at the threshold all compatible words are cyclic shifts. The lower bound holds even for the lag-one fraction alone.

Let compatible histories $X,Y$ have least periods $p\ge q$. We show that if $n\ge3p-1$ and they are distinct up to shift, then $p$ is odd, $q=2$, and $n\le3p$. Reverse both if necessary so $X$ has the earlier deletion. Reversal preserves shift equivalence and the cyclic mismatch fractions. Number original ticks from zero. The two histories agree before the earlier deletion and after the later deletion, and satisfy $X_{i+1}=Y_i$ from the earlier deletion up to but excluding the later one. If the unshifted strings agree on the whole record, its length at least $p+q$ lets us compare $Y_i$ and $Y_{i+p}$ for $q$ consecutive starts, so $Y$ has period $p$ and the two histories agree everywhere. Otherwise let $S=\{i:X_i\ne Y_i\}$ on the record, with first and last elements $a,b$ and span $d=b-a$. The agreement $X_{i+1}=Y_i$ still holds on $[a,b)$.

If $q=1$, each $X$ residue occurs at least twice in the original record, so the constant survivors make $X$ constant. If $p=q$ and $d\ge p$, shifted agreement covers a whole period. If $p=q$ and $d<p$, the nonempty mismatch set, which is $p$-periodic within the record, would contain two occurrences of one residue separated by $p$ since $n\ge2p$. Thus assume $p>q\ge2$.

**Short mismatch span $d<p$.** Write $E_i=\mathbf{1}_{i\in S}$. On $0\le i<n-q$, the bit $F_i=E_i\oplus E_{i+q}=X_i\oplus X_{i+q}$ is $p$-periodic. Each residue has at least two indices in this range, since $n-q\ge2p$. Each of $E_i,E_{i+q}$ has at most one mark per residue. Their occupied residue sets must therefore coincide, as otherwise $F$ has a single mark in a residue with at least two indices. Their total mark counts are equal, so the first and last $q$ ticks of the record contain the same number of marks of $E$. They cannot both contain a mark because their closest sites are $n-2q+1>p$ apart. Thus neither contains a mark.

Now $S$ and $S-q$ have the same residues modulo $p$. With $g=\gcd(p,q)$, the entire class of $a$ modulo $g$ is represented in $[a,a+p)$ by members of $S$. In particular $a+p-g,a+p-q\in S$ and $d\ge p-g\ge q$. For any $i\in S$ with $i+q>b$, the representative of $i+q$ within $S$ is $i+q-p$. The two marks of $F$ in residue $i$ occur at $i$ and $i-p$, both valid because $S$ avoids the two tails. Periodicity excludes $i+p$ and $i-2p$ from the comparison range, giving $n-q-p\le i<2p$. At $i=a+p-q$ and $i=b$ this yields $a\ge n-2p\ge p-1$ and $b<2p$.

For $a\le i<b$ we have $0\le i+1-p<a$. By the shifted agreement and the agreement before $a$, $Y_i=X_{i+1}=X_{i+1-p}=Y_{i+1-p}$. There are at least $q$ consecutive starts, so $q\mid p-1$. Now $g=1$ and $S$ fills $[a,a+p)$, with $d=p-1$. For $a\le i<b$ the equality $X_{i+1}=Y_i$ and the mismatch at $i+1$ force $Y_i\ne Y_{i+1}$. These starts cover a period of $Y$, so $Y$ alternates and has least period $2$. Since $q\mid p-1$, $p$ is odd. Finally $b=a+p-1<2p$ and $a\ge n-2p$ imply $n\le3p$.

**Long mismatch span $d=p+t$.** Translate $a$ to zero and write the record as $[-l,d+r]$ with $l,r\ge0$. The shifted agreement is now on $[0,d)$. Comparing $X$ at distance $p$ gives the following equalities in the indicated half-open intervals.
$$
\begin{array}{c|c}
\text{interval of }i & \text{equality}\\
[-\min(l,p-1),0) & Y_i=Y_{i+p-1}\\
[0,t) & Y_i=Y_{i+p}\\
[t,t+\min(r,p)) & Y_i=Y_{i+p+1}.
\end{array}
$$
The first compares $X_i,X_{i+p}$. The other two compare $X_{i+1},X_{i+p+1}$. If two shifts of $Y$ agree on $q-1$ consecutive sites, they agree on the missing site by equality of cyclic weights. Thus any row of length at least $q-1$ gives a period of $Y$. If $l\ge q-1$, the first row implies $X_0=X_p=Y_{p-1}=Y_0$, contradicting the mismatch at zero. If $t\ge q-1$, then $p$ is a period of $Y$ and shifted agreement on $p$ sites makes the histories shifts. If $r\ge q-1$, then $q\mid p+1$. For $t>0$ this gives $X_d=X_t=Y_{t-1}=Y_d$, contradicting the mismatch at $d$. For $t=0$, $p>q$ gives $p\ge2q-1$ and $r=n-p-1-l\ge2p-q\ge p+q-1$. In this suffix the histories agree, so comparing $X$ at distance $p$ gives $q-1$ equalities for $Y_i,Y_{i+p}$. Therefore $q\mid p$ as well, impossible.

Consequently $l,t,r\le q-2$ and $l+t+r=n-p-1\ge2p-2\ge2q$, so $t>0$. The three intervals in the table are consecutive and cover each residue modulo $q$ at least twice, in different rows. Set $M_j$ to the majority of $Y_{j-1},Y_j,Y_{j+1}$. Two of the three equalities hold at each residue, so $M_{i+p}=Y_i$ everywhere. The majority operation flips exactly the sites whose neighbors are both opposite. Every cyclic edge crossing from the flipped set to its complement loses a transition, and every other edge keeps its transition status. Since $M$ is a rotation, neither loss nor a nonempty proper flipped set is possible. All sites cannot flip, since the nonempty middle row gives equality with the unflipped center $Y_{i+p}$ for some $i$. If none flips, $p$ is a period of $Y$, again making the histories shifts. This finishes the upper bound for the pair.

For even $B\ge4$, any odd $p\le B-1$ has $3p<3B-1$. For odd $B\ge3$ use $n\ge3B+1$ to exclude every exception. For the even lower example take $n=3B-2$. Use a single one at residue $B-1$ modulo $B$ or at residue $1$ modulo $B-1$, with other bits zero. Deleting tick $B$ or tick $1$, respectively, leaves ones only at survivor indices $B-1,2B-2$. The lag-one fractions are $2/B$ and $2/(B-1)$. For odd $B\ge3$ use $n=3B$, $X_i=(i\bmod B)\bmod 2$ and $Y_i=i\bmod 2$. Deleting $X_B$ or $Y_{2B-1}$ leaves identical survivors: outside $[B,2B-1]$ the histories agree and $X_{i+1}=Y_i$ for $B\le i<2B-1$. The lag-one fractions are $(B-1)/B$ and $1$. For $B=2$, $010$ and $000$ give the same survivors after deleting the middle bit, while four consecutive ticks of an alternating word retain both labels after any single deletion. At that length two compatible alternating words are shifts, and two compatible constant words are equal. For $B=1$, all profiles have value zero. To obtain a witness at a shorter positive duration $m$, truncate both originals to length $m$ and replace each deletion address by its minimum with $m-1$. The resulting survivors are the common prefix of length $m-1$.

For $B=3644$ the threshold is 10931 original ticks and 10930 surviving labels. One marked erasure requires 7288 original ticks. The deletion result concerns one actual history with its duration known, and the recovered fractions use uniform phase on its compatible cyclic word.

For one unlocated deletion and one retained label error, the sharp duration is $4B$ at every period cap $B\ge6$. Under a joint calibration of endpoint density and two lag fractions, the cap $3644$ reduces to a fixed period of $2916$, with sharp recovery at $8747$ original ticks. [Four-row proof](exact-mixed.md) · [Joint calibration](calibrated-clock.md) · [Bounds for several retained errors](mixed-deletion.md).

Given exact density, lag four is the most tolerant single reading among the first seven. Lags four and six or four and seven are tied for the best pair. Knowing the exact period and all first seven lags without the weight has sharp one-error duration 11664 ticks. [Lag selection and the weight obstruction](calibrated-clock.md#which-early-lags-to-measure-when-the-density-is-exact).

When the actual period is already known to be $2916$, a sufficiently accurate half-period mismatch supplies the weight parity needed for the shorter sharp duration. The boundary tolerance is $1/1458$, with a distinct collision at equality. [Antipodal readout](calibrated-clock.md#antipodal-parity-in-place-of-labeled-density).

### Move and wait records on one edge

A clean tick-indexed move/wait record supplies the transition bit $u_t$ at each effective step. On the declared single edge, $u_t=x_t\oplus x_{t+1}$, with zero for a wait and one for traversing the edge. Integrating these bits recovers consecutive endpoint labels up to global complement, which preserves every lag mismatch. Thus $2B-3$ consecutive recorded moves or waits suffice in the clean case. The same lower example loses one observed label when converted to transitions, giving two distinct lag profiles that agree on the first $2B-4$ transition bits. One slot per step, or an equivalent exact tick-addressed event list with known start and end, is necessary for interpreting a zero as a wait. This clean conversion does not preserve the label-error budget: an incorrect move bit can change all subsequent reconstructed labels.

### Same-history paired phases

Across histories, retain which decoded cyclic word is used at each lag. The mismatch mean $X_j$ is the average over that word's phases. For a fixed target $q_j^\star$, the product $(I_j^{(1)}-q_j^\star)(I_j^{(2)}-q_j^\star)$ from two independent uniform phases of the same word has conditional mean $(X_j-q_j^\star)^2$. Thus a sufficiently long labeled record can supply the conditional statistic by counting once, or simulate the pair by drawing two independent positions in its decoded period. If a record has no short completion it lies outside the tested short class, subject to the declared timing and error model. The estimator requires the two phase samples to preserve the same word even if the surrounding experimental histories are randomized. Replicates made from independently redrawn words omit the between-history variance.


The same universal label-record thresholds hold over any alphabet with at least two symbols. For distinct sequences, pick a mismatched position and project one of its labels to one and all other labels to zero. The projected pair remains distinct and has no more Hamming discrepancies than the original pair. The binary examples give the lower bounds for the larger alphabet. The move/wait conversion is specific to the fixed two-endpoint edge.

The retained-record proof applies to all integer periods and budgets. The short independent replay checks every pair of binary words at small periods and the sharp examples. From this directory run:

    rustc --edition=2024 -C overflow-checks=yes -D warnings -O retained-replay.rs -o /tmp/waist-retained
    /tmp/waist-retained
