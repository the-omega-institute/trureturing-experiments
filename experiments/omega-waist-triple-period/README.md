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
