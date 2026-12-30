# Length 1458 is excluded at lag 453

Fix the mismatch fractions $q_j=2(14\min(j,1)+2\min(j,7))/729$. A cyclic binary word of length $1458$ that realizes the observations through lag $363$ must have weight $59$ after complementation to weight at most $729$. The observations through lag $453$ exclude even that weight. In lags $364$ through $487$ the positive excess over $56/729$ sums to at least $43/729$ across at least fifteen lags, while some lag in $364$ through $728$ must fall below it. The shortest period through lag $363$ remains open.

## Reduction to the possible weights

Complement if needed so $w\le729$. Put $N=1458$ and $A_j=\sum_{i\bmod N}x_ix_{i+j}$. Since the fraction is $2(A_0-A_j)/N$, the prescribed positive lags give $w=A_0=56+c$ and $A_j=c+4(7-j)_+$, with $0\le c\le673$. At horizon $7\le m<729$ the unobserved overlaps have sum
$$
U=\sum_{j=m+1}^{N-m-1} A_j=2912-c(2m-111-c).
$$
The circular Hamming half-distance $w-A_j$ is subadditive in $j$. At $m=363$ each distance up to $729$ is a sum of at most three observed distances, each with half-distance at most $56$. Thus every missing overlap is at least $\max(0,c-112)$. The bound $U\ge731\max(0,c-112)$ fails for every integer $5\le c\le673$, as the replay checks directly.

For any real vector $h$ on the $N$-cycle, write $R_j=\sum_i h_i h_{i+j}$. Expanding a squared norm gives
$$
0\le \sum_i\left(\sum_j h_jx_{i+j}\right)^2
=\sum_j A_jR_j
\le A_0R_0 + 2\sum_{j=1}^m A_jR_j+U\max_{m<j\le729}R_j.
$$
The replay uses integer, symmetric vectors. For $d=\min(i,N-i)=27k+r$ with $0\le r<27$, put $h_i=(27-r)v_k+rv_{k+1}$ from the 28 knots $v$ in the source, with $h_{729}=27v_{27}$. These are fixed test vectors. At $(m,c)=(363,4)$ we get $(U,R_0,\max R_j)=(468,50392476,13824446)$ and upper bound $-177700400$. At $(453,3)$ the values are $(536,534552282,133103268)$ and upper bound $-29704566$. Both contradict nonnegativity. It remains to exclude $c\le2$ using only lag $363$.

## A local inequality forces three runs

Use the ten backward-offset triples $T=\{0,a,b\}$ with $1\le a<b\le5$. A hit at $i$ means all three positions $i-T$ are occupied. Mark a hit if the preceding six sites have no hit of that type. Two successive marks of a type have forward gap at least $364$. Gaps $1$ through $6$ contradict the definition and gaps $7$ through $363$ align three distinct occupied pairs, exceeding the observed cap of two. If there were four marks, the gaps would be a permutation of $(364,364,365,365)$ or $(364,364,364,366)$. For each type and each gap multiset the replay counts forward pairs between consecutive triples at lags $359$ through $363$. The two triples are disjoint and every counted pair has a different ordered pair of endpoints. Some lag has more than two pairs in all twenty cases. Thus each type has at most three marks.

Let $L$ count the ends of the first seven ones in every run of at least seven. A marked triple needs offsets through $5+6=11$. Use bit zero for the newest bit in a twelve-bit window $z$. In the replay the masks $T$ are represented by $(7,11,13,19,21,25,35,37,41,49)$, with weights $b=(9,9,9,7,8,7,4,4,4,2)$. Set $a=(-3,6,6,6,4,1,-6,-14,-1)$ and let $g_T(z)$ indicate a mark. Each window is an edge from its eleven-bit prefix to its eleven-bit suffix. Its cost is
$$
C(z)=\sum_T b_Tg_T(z)+14[\,z\bmod256=127\,]-z_0\sum_{j=0}^8a_jz_j.
$$
Starting with potential zero, replace the potential of each state by the minimum of its current value and the old potential at each incoming edge's prefix plus that edge's cost. Pass 37 is unchanged. The replay checks that $C(z)+p(\mathrm{prefix})-p(\mathrm{suffix})$ is nonnegative for all 4096 windows. The potentials telescope on the cyclic word, so
$$
224-c=\sum_{j=0}^8a_j A_j\le 3\sum_T b_T+14L=189+14L.
$$
In particular $L\ge3$.

## Pair count for the three runs

Select the first seven sites in three distinct runs. Consecutive selected starts have gaps at least eight, since distinct runs have a separating zero. A gap in $[8,363]$ would align seven occupied pairs. A gap $D\in[364,367]$ gives three pairs at $D-4\in[360,363]$. Both violate the cap, so all three gaps are at least $368$.

Call the selected seven-site blocks cores. Remove those blocks and the $r$ occupied sites within outward distance $1$ through $7$ of a core end. Each such site gives a distinct pair at lag $7$ with a core site. Hence $r\le c$. The residual set $S$ has no triple of span at most six. To see this, align the first site of a putative triple with each core start. Its start is at least eight sites in both directions from each core start by the deletion. A distance at most $363$ now gives three aligned pairs, so its two gaps to adjacent core starts must be at least $364$. The two other gaps are at least $368$. Their sum would exceed $1458$.

For any support $Y$, define the score
$$
J(Y)=\sum_{j=1}^9 q'_j A_j(Y)-4|Y|,\qquad q'=(8,8,8,6,4,2,-3,-2,-1),
$$
with weights zero beyond lag nine. All positive pairs in $S$ join consecutive sites. Charge half the weight of each to each endpoint. When a site has short adjacent gaps $i,j\le6$, charge the pair across both gaps to that site as well. This pair has lag $i+j\ge7$, and each such pair is charged at most once because the short forward arc has just that one intermediate site. In the replay $q'_i+q'_j+2q'_{i+j}\le8$ for those gaps. A site with one short gap receives at most four. The uncharged pair weights are nonpositive, so $J(S)\le0$.

A core has score $120$ and different cores cannot interact at lags at most nine. Core sites and residual sites have separation at least eight, so their interactions are nonpositive. A removed site at outward distance $d\in[1,7]$ from a core end contributes at most
$$
p_d=-4+\sum_{j=d}^{d+6}q'_j+\sum_{j=8-d}^{6}q'_j,
$$
apart from pairs with other removed sites. The second sum bounds all positive interactions with the residual on that side. The possible values are $(29,21,16,14,16,20,26)$. Two removed sites on different sides have separation at least eight and give no positive contribution. On the same side, the replay checks $p_d+p_e+q'_{e-d}\le58$ for $1\le d<e\le7$. There are at most two such sites because $r\le c\le2$. Consequently $J(x)\le360+29c$. Direct substitution gives $J(x)=368+26c>360+29c$. This eliminates $c=0,1,2$.

The first positive lag requires $16L'/729$ to be an integer for any realizing cycle length $L'$, so $729\mid L'$. Repeating a length-$729$ word twice would give a length-$1458$ word with the same mismatch fractions. Thus every realizing period through lag $453$ is at least $2187$.

## What a word must do just beyond 452

**Two repeated pairs.** In the weight-$59$ case, mark each four-site pattern $P$ containing offset zero and three other offsets from $1$ through $5$ as for triples. Let $G_P$ count its marks. In mask order $(15,23,27,29,39,43,51,45,53,57)$, use $u=(44,40,38,40,36,36,32,38,36,36)$ and $v=(-23,23,23,21,19,19,-15,-13,-18,-7,-14)$. The two other sites are unrestricted. Drop the run term. Use thirteen bits, with twelve-bit states. Discard a window $z$ if it contains four or more occupied pairs at lag seven, since $A_7=3$ globally. On the remaining $7884$ edges the same iteration stabilizes at pass $33$. The potential minimum is $-186$. The reduced costs range from $0$ to $146$ with $4072$ zeros. Thus
$$
425=\sum_{j=0}^{10}v_j A_j\le\sum_P u_P G_P,\qquad \sum_P u_P=376.
$$
A mark $(P,i)$ requires all of $i-P$ occupied and no same-type hit at the preceding six sites. Window $z$ goes from $\lfloor z/2\rfloor$ to $z\bmod4096$ at cost $\sum_P u_P g_P(z)-z_0\sum_{j=0}^{10}v_j z_j$, where $g_P$ indicates a mark. If $\sum_P\binom{G_P}{2}\le1$, at most one type has two marks and the rest at most one each. This gives at most $376+44=420$. Thus there are at least two pairs counted as $(P,\{i,j\})$, possibly of the same type. Marking gives circular distance $d\ge7$. Aligning the copies gives $A_d\ge4$, so $d>363$.

Suppose now the word agrees through lag $452$. To bound the missing pairs we retain the loss at each lag in the squared-norm proof instead of replacing every coefficient by the same upper bound. The following integer table is used in the replay. For $t=\min(i,N-i)$ start at $y_0=10^{12}$ and use
$$
y_s=\left\lfloor\frac{y_{s-1}(355t)^2}{(113\cdot729)^2(2s)(2s-1)}\right\rfloor\quad(1\le s\le8),
\qquad T_i=\left\lfloor10^{-6}\sum_{s=0}^8(-1)^s y_s\right\rfloor .
$$
Take $h_i=\lfloor 1/2+10^{-6}\sum_k b_k T_{ki\bmod N}\rfloor$ with the nine $(k,b_k)$ pairs
$$
(2,10886),(3,8737),(6,3212),(9,1827),(12,1117),(15,660),(18,332),(23,116),(28,52).
$$
No approximation is needed to justify the norm inequality. With $R$ as before, set $M=\max_{453\le j\le729} R_j$ and $D_j=2(M-R_j)$ on this interval, zero for smaller circular distances. Let $n_j$ be the number of unordered occupied pairs at distance $j$, so $n_j=A_j$ for $1\le j<729$ and $n_{729}=A_{729}/2$. The unobserved ordered mass is $542$. Hence
$$
\sum_{j=453}^{729}n_jD_j\le
59R_0+2\sum_{j=1}^{452} A_jR_j+542M=72\,155\,876\,984,
\qquad M=36\,495\,190\,472.
$$
Indeed the right side minus the left side is precisely the nonnegative squared norm. For endpoints $459,478,487$ the minima of $D_j$ from $453$ through the endpoint are respectively $72890705932,37095731962,24300079200$. Thus the cumulative numbers of pairs in those three intervals are at most $0,1,2$. In particular the mismatch fraction jumps from $112/1458$ at lag $452$ to $118/1458$ throughout lags $453$ through $459$. Even one additional plateau observation at any lag from $453$ through $487$ is impossible.

Each pair of marks of the same type must now have $d\ge512$. Distances through $452$ are excluded by the cap. At $453\le d\le511$ its two disjoint copies give sixteen distinct cross pairs. For each offset set $P$ enumerate the sum $\sum_{a,b\in P}D_{d+a-b}$. The minimum over all ten shapes and 59 distances is $75165198900$, larger than the entire budget. The shape $\{0,1,2,3\}$ at distance $512$ fits this particular cross-pair budget. Three marks of one type would require $3\cdot512>1458$ sites around the circle. Hence at least two types repeat.

**A drop in the mismatch rate.** Set $L=364$ for the original observations, or $L=512$ under agreement through $452$ by the spacing bound. In both cases
$$
\sum_{j=L}^{728}(A_j-3)_+\ge2.
$$
For $d<729$ orient each mark pair along its shorter arc. Its four starting sites belong to $I_d=\{i:x_ix_{i+d}=1\}$. They determine the mark and its type uniquely because the occupied quartet has a unique endpoint with the other three sites at most five steps behind. If the displayed sum were at most one, at most one ordinary pair could occur, using all four sites at the unique lag with $A_d=4$.

Thus at least one of the two mark pairs must be antipodal. It projects to four sites modulo $729$, each with both lifts occupied. For each projected pair $r,r+f$ with $1\le f\le5$, both lifts of $r+f$ are starts in $I_{729-f}$. A start and $f$ recover the projected pair. The six internal pairs of the quartet use at most five distances, so some $I_{729-f}$ contains two antipodal pairs. Under the assumed bound these would exhaust its four sites, which cannot fit a short quartet. Both mark pairs must therefore be antipodal. Their projections are distinct since each projected quartet recovers its short-arc endpoint and type, hence both marks. Distinct quartets share at most three sites. Together they have at least $12-3=9$ distinct internal pairs. Yet $\sum_{f=1}^5\lfloor A_{729-f}/2\rfloor\le6$, a contradiction.

**Fifteen lags above the plateau.** Use only the data through $363$. Put $I=\{364,\ldots,487\}$ and $H=\sum_{j\in I}(3-A_j)_+$. Set $N=1458$. For the $59$ occupied sites take the corresponding $1458$th roots of unity $z_s$. A common rotation makes $S_1$ real and nonnegative, where
$$
S_k=\sum_s z_s^k,\qquad f_k=|S_k|,\qquad P_k=f_k^2=\sum_{j=0}^{N-1}A_j\cos(2\pi jk/N).
$$
The powers $P_k$ eliminate the phases. To bound $H$ we will also use the fact that the first and fourth moments come from the same sites.

Each row below gives $\sum_k W_kP_k\ge-B$ under the indicated condition. Omitted weights are zero. The last column measures the margin over $42$ units of deficit.

| Condition | $(k,W_k)$ | $B$ | $t/10^6$ | $G-42t$ |
|---|---|---:|---:|---:|
| $f_1\le32$ | $(1,-6),(3,1)$ | $6144$ | $9$ | $29411612$ |
| $f_1\ge33$ | $(1,33),(2,53),(3,16),(5,5),(8,3),(11,1)$ | $-35937$ | $102$ | $632723210$ |
| $f_4\le22$ | $(2,18),(4,-7),(8,1)$ | $3388$ | $71$ | $77806940$ |
| $f_4\ge24$ | $(2,25),(3,35),(4,26),(5,9)$ | $-14976$ | $6$ | $41522660$ |
| Remaining case | $(1,-601),(2,9300),(3,1950),(4,-614),(5,2016),(6,260),(7,9),(8,965),(9,27),(10,1),(11,346),(14,72),(23,2),(36,1)$ | $769933$ | $31030$ | $4392093680$ |

The first four bounds follow immediately from the indicated amplitude and $P_k\ge0$. In the remaining case $32<f_1<33$ and $22<f_4<24$. Set $\eta=\overline{S_4}/f_4$, $u=\Re\eta$, and $a=(9,-1,-46,100,-109,48)$. Summing half the squared modulus of $\sum_{i=0}^5a_i(z^i+\eta z^{11-i})$ over the occupied sites gives
$$
0\le59\sum_i a_i^2+\sum_{k=1}^{11}\Re((p_k+\eta q_k)S_k),\qquad
p_k=2\sum_i a_i a_{i+k},\quad q_k=\sum_{i+j=11-k}a_i a_j
$$
with zero extension. The terms at $1,4$ are $(p_1+u q_1)f_1$ and $(u p_4+q_4)f_4$. In particular $p_7=0$ and $q_7=2a_0a_4+2a_1a_3+a_2^2=-46$. At each other index $k\in K=\{2,3,5,6,7,8,9,10,11\}$, completing the square gives
$$
\Re((p_k+\eta q_k)S_k)\le W_kP_k+\frac{p_k^2+q_k^2+2u p_k q_k}{4W_k}.
$$
The resulting upper bound is affine in $u$. Since $q_1>0$ and $p_4<0$, its slope is at least
$$
32q_1+24p_4+\sum_{k\in K}\frac{p_kq_k}{2W_k}=\frac{67363867}{13650}>0.
$$
We may therefore use $u=1$. For $l\le f\le r$, $(f-l)(f-r)\le0$ gives $f\ge(f^2+lr)/(l+r)$. The coefficients of $f_1,f_4$ are negative. Apply this bound on the two indicated intervals, with
$$
h_1=(p_1+q_1)/65=-39086/65,\qquad h_4=(p_4+q_4)/46=-14137/23.
$$
Both $h_i\le W_i$. The constant term is
$$
59\sum_i a_i^2+32\cdot33h_1+22\cdot24h_4+\sum_{k\in K}\frac{(p_k+q_k)^2}{4W_k}
=\frac{9007008150776127143}{11698443829800}<769933.
$$
Increasing the two coefficients to $W_1,W_4$ and adding the nonnegative terms at $14,23,36$ proves the last row.

To reproduce the margins, use the table $T$ above, with $|T_i-10^6\cos(2\pi i/N)|<2$ as verified below. Set
$$
r_j=2\sum_k W_kT_{kj\bmod N},\quad M=\max_{364\le j\le729}r_j,\quad D_j=M-r_j,\quad
C=59r_0/2+\sum_{j=1}^{363}A_j r_j .
$$
The unobserved unordered counts $n_j=A_j$ for $364\le j<729$ and $n_{729}=A_{729}/2$ sum to $538$. Since $\sum_j A_j=59^2$, the scaled error is bounded by $E=6962\sum_k|W_k|$. Hence
$$
\sum_{j=364}^{729}n_jD_j\le C+538M+10^6B+E.
$$
On $I$, $A_jD_j\ge3\min(D_j,t)-t(3-A_j)_+$. All other charges are nonnegative. Thus
$$
tH\ge G=3\sum_{j\in I}\min(D_j,t)-C-538M-10^6B-E>42t.
$$
Integrality gives $H\ge43$. Each unit adds $1/729$ to the excess mismatch and each lag contributes at most three units. At least fifteen lags rise above the plateau. If exactly $15$ rise, their overlaps sum to $45-H\le2$, so at least $13$ of those lags have zero overlap.

**What the common support adds.** Here is a control array with $H=39$. Keep the data through $363$. Use three on $I$ except for zeros at $364$ through $368$ and $399$ through $406$. For $488\le j\le729$ set
$$
\begin{aligned}
a_j={}&2[584\le j\le621]+[j=622]-[j=594]+[j=602]\\
&+3[664\le j\le696]+2[j=680]-2[j=688]+2[j=697]+[703\le j\le729]+[j=729].
\end{aligned}
$$
Reflect the entries. The total is $59^2$ and the minimum scaled cosine transform is $366644$ at $k=8$, above the error bound $6962$. The fold modulo $18$ is the cyclic autocorrelation of $(4,5,2,2,2,5,4,6,4,6,5,2,4,2,1,2,1,2)$. Even the ten sites $\{0,1,2,3,5\}$ and their translates by $680$ taken together fit all lag and residue capacities. They include two repeated marked quartets with offsets $\{0,1,2,3\}$ and $\{0,2,3,5\}$ when all other sites are empty. Shifting either quartet back by one to six steps always leaves that set. The array passes these tests, yet the bound $H\ge43$ rules out any common binary support. This comparison tests partial placements only. The full observations through $363$ still leave the existence question open.

## Three completions passing the norm and residue tests at 452

A symmetric integer array can satisfy the prefix data, all squared-norm tests and the residue-count test modulo $18$ and still violate the four-site condition. Here is one such array $a$. Take $a_0=59$ and the prescribed entries through $452$. Put $a_{729}=2$. For $453\le j<729$ set $s=729-j$ and take
$$
a_j=[s\le207]+[173\le s\le206]+[s\in E]-[s\in\{131,148,164\}]+2[j=519]-2[j=524],
$$
where
$$
\begin{aligned}
E=\{&6,13,19,26,32,38,45,51,58,64,70,75,80,85,89,94,99,104,109,114,119,123,\\
&174,178,181,185,188,192,195,199,202,206\}.
\end{aligned}
$$
Reflect to fill the other lags. The sum is $59^2$, and all entries at circular distances at least seven are integers from zero to three. For an actual word the occupancies $t_i$ in the eighteen residue classes would satisfy $\sum_i t_it_{i+k}=\sum_{j\equiv k\bmod18}a_j$. All eighteen equalities hold with the nonnegative vector
$$
t=(0,0,3,2,4,1,3,5,5,3,4,4,4,4,6,4,3,4),\qquad \sum_i t_i=59.
$$

To check the spectrum, the same integer table satisfies $|10^{-6}T_i-\cos(2\pi i/N)|<2\cdot10^{-6}$. Indeed the angle changes by less than $3\cdot10^{-7}$ using $355/113$ for $\pi$. The Taylor remainder is at most $(355/113)^{18}/18!<1.4\cdot10^{-7}$. Each recurrence multiplier is less than five, so all internal floors together cost less than $10^{-12}\sum_{k=0}^7(8-k)5^k<1.3\cdot10^{-7}$ before the final flooring error of less than $10^{-6}$. The minimum of $\sum_i a_i T_{ki\bmod N}$ over $0\le k\le729$ is $28204$, attained at $k=2$. The accumulated error in scaled units is below $2\cdot59^2=6962$. By symmetry every eigenvalue of the circulant matrix is positive, so every squared-norm test passes. The repeated four-site condition fails because the entire tail is capped at three. This distinguishes an admissible array for these tests from a binary support. It does not decide the other completions at lag $452$.

Move one unit from lag $547$ to $551$ and reflect the edit. Folding is unchanged since $551\equiv-547\pmod{18}$. The minimum scaled transform becomes $97140$ at $k=2$. The entries from $547$ to $555$ are now $(1,3,2,2,4,2,2,2,3)$. They accommodate the cross counts $(1,1,2,2,4,2,2,1,1)$ of $\{2,3,4,6\}$ and its translate by $551$. The eight sites also fit the short pair counts and residue capacities. Yet the entire sum of positive overlap excesses from $512$ to $728$ is one. A single repeated shape can fit the array while two forced repetitions rule it out.

**Can two shapes share one support?** Start again with the first array. Move one unit each from $537$ and $561$ to $555$, and one from $562$ to $554$, reflecting all changes. The fold is unchanged, and the least scaled score is $98008$ at $k=2$. Only the proposed entry $a_{555}=5$ exceeds three on $7$ through $728$, giving excess exactly two. Each of $\{6,7,8,11\}$ and $\{6,9,10,11\}$ separately fits with its translate by $555$, both in lag counts and in residue capacities. But $a_{729}=2$ rules out an antipodal mark pair, which needs eight starts. Both forced pairs must use four starts in $I_{555}$ since $555$ is the only possible separation with four overlaps. Their distinct quartets exhaust its five sites. They share a site, so unwrap within five steps on either side of it. Each pair of starts $u<v$ supplies a distinct occupied pair $(u,v+555)$. Thus $\sum_{j=556}^{565}A_j\ge10$, whereas $(a_{556},\ldots,a_{565})=(2,1,1,1,1,0,0,1,1,0)$ sums to eight.

## Reproduction

From the repository root run

    rustc --edition=2024 -O -C overflow-checks=yes experiments/omega-waist-lag-453/replay.rs -o /tmp/omega-waist-lag-453
    /tmp/omega-waist-lag-453

The replay checks the 669 integer weight exclusions from the missing mass, the two squared-norm bounds, the 20 four-mark cases, all 4096 local inequalities, and the pair charging tables. It also checks the restricted 13-bit mark graph, the five bounds for the 43-unit deficit and its 39-unit control array, the missing-pair budget, all 590 placement costs and all three positive-spectrum completions.
