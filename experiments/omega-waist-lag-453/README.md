# Length 1458 is excluded at lag 453

Fix the mismatch fractions $q_j=2(14\min(j,1)+2\min(j,7))/729$. A cyclic binary word of length $1458$ that realizes the observations through lag $363$ must have weight $59$ after complementation to weight at most $729$. The observations through lag $453$ exclude even that weight. The shortest period through lag $363$ remains open.

## Reduction to the possible weights

Complement if needed so $w\le729$. Put $N=1458$ and $A_j=\sum_{i\bmod N}x_ix_{i+j}$. Since the fraction is $2(A_0-A_j)/N$, the prescribed positive lags give $w=A_0=56+c$ and $A_j=c+4(7-j)_+$, with $0\le c\le673$. At horizon $m$ the unobserved overlaps have sum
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

## Reproduction

From the repository root run

    rustc --edition=2024 -O -C overflow-checks=yes experiments/omega-waist-lag-453/replay.rs -o /tmp/omega-waist-lag-453
    /tmp/omega-waist-lag-453

The replay checks the 669 integer weight exclusions from the missing mass, the two squared-norm bounds, the 20 four-mark cases, all 4096 local inequalities, and the pair charging tables.
