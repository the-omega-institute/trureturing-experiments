# Calibrating a periodic gate clock before recovering its history

A short periodic binary history on a fixed reversible edge has an unknown least period $L\le3644$. Each lag fraction $q_j$ is the uniform-phase probability that the two endpoint labels $j$ ticks apart differ, so $q_j=2C_j/L$ with $C_j\in\mathbb Z$. Write $W$ for the number of ones in one cycle. Three measurements from the same actual history can force $L=2916$ and $W=117$. Under that calibration, a record of known original duration with exactly one unlocated deletion and at most $e\ge0$ mislabeled survivors recovers the full lag profile at the sharp duration $(e+2)2916-1$. In particular $8747$ original ticks are necessary and sufficient for one error. The calibration can be verified before attempting to decode the retained record.

## Exact joint tolerances for the three readings

Let the absolute density error relative to $13/324$ be at most $\delta$, and the maximum of the absolute lag-six and lag-seven errors relative to $52/729$ and $56/729$ be at most $\epsilon$. Both budgets are nonnegative and inclusive. The measurements constrain the same periodic history. The tolerances force the calibrated period and weight if and only if every row of the table satisfies $\delta<\delta_0$ or $\epsilon<\epsilon_0$.

| $\delta_0$ | $\epsilon_0$ | $L$ | $W$ | $C_6$ | $C_7$ |
|---:|---:|---:|---:|---:|---:|
| $0$ | $1/16038$ | 3564 | 143 | 127 | 137 |
| $13/945108$ | $56/2126493$ | 2917 | 117 | 104 | 112 |
| $1/35316$ | $2/79461$ | 2943 | 118 | 105 | 113 |
| $1/21708$ | $1/48843$ | 3618 | 145 | 129 | 139 |
| $115/1063044$ | $28/2391849$ | 3281 | 132 | 117 | 126 |
| $1/8748$ | $0$ | 2187 | 88 | 78 | 84 |

For sufficiency, at any trial $L$ choose $W,C_6,C_7$ by rounding $13L/324,26L/729,28L/729$ to nearest integers, respectively. Every actual word at that length incurs coordinate errors at least the resulting pair
$$
\left(
\frac{|324W-13L|}{324L},
\frac{2\max(|729C_6-26L|,|729C_7-28L|)}{729L}
\right).
$$
The exact [integer replay](calibration-replay.rs) scans $1\le L\le3644$, excluding $2916$. It compares pairs by integer cross multiplication after canceling their coordinate denominators $324$ and $729$. The six rows are the distinct nondominated minima. Thus any rival period violates at least one tolerance unless one of the six rows is admitted. The last row enforces $\delta<1/8748$, so at $L=2916$ only $W=117$ is possible.

For necessity, each row is realized by a cyclic binary word. Put $g=C_7-C_6$, $s=C_6-6g$ and $h=W-C_7$. Use one run of $7+h$ ones, $g-1$ runs of seven ones and $s$ singleton runs, with seven zeros following each run. Put all unused ticks as extra zeros at the final gap. The replay verifies that all these counts and the extra gap are admissible. At lag $j=6,7$ no overlap crosses a zero gap, so the half count is $jg+s$ and the weight is $W$. The unique longest zero gap forces the listed least period. A row is therefore a genuine rival, including at equality in both calibration tolerances.

In particular if the two lag readings use the previous strict tolerance $28/(729\cdot3281)$, a strict density tolerance $1/8748$ is enough. Exact readings force both $729\mid L$ and $324\mid L$, which explains the period $2916$. All statements use labeled endpoint density on the same actual word. If the labels have been exchanged, use their corresponding density target.

## The exact duration after calibration

Put $p=2916$. Write $A$ and $D$ for the Hamming distances over one period between two compatible candidates in straight and one-step alignment, respectively. If the words are not rotations, both distances are positive. Both are even since the calibration fixes their weight, so $A,D\ge2$. Reverse the records if necessary so the first word deletes the earlier address $a$ and the second deletes $b\ge a$. In the aligned survivors, use the straight comparison outside $[a,b]$ and the one-step comparison on $[a,b)$.

At duration $kp-1$, write $b-a=sp+r$ with $0\le r<p$. The full straight comparison has at least $kA-1$ disagreements. Removing $[a,b]$ discards at most $(s+1)A$, and the shifted comparison contributes at least $sD$. Hence the survivor Hamming distance is at least
$$
(k-s-1)A+sD-1\ge2(k-1)-1.
$$
The coefficients are nonnegative since $s\le k-1$. Taking $k=e+2$ gives more than $2e$ disagreements, so both candidates cannot fit the same record within their flip budgets. Thus any feasible word gives the complete profile by counting mismatches in one cycle.

The lower witness obeys even the full exact seven-lag prefix. Mark fixed singles at $20+9j$ for $0\le j<54$, and at $p-10$. Add runs starting at $600+24i$ for $0\le i<8$, the first of length twelve and the others of length seven. The first candidate adds a singleton at $p-2$ and the second at $p-1$. Each has weight $117$ and a unique longest zero gap. Through lag seven, no overlap crosses the gaps between runs and both have $C_j=56+8j$ for $1\le j\le7$. At lag eight the singleton at $p-2$ forms one additional overlap with the mark at $p-10$, so $C_8$ is $112$ versus $113$.

At duration $(e+2)p-2$, delete the first $p-2$ mark of the first word and the first $p-1$ mark of the second. The only shifted survivor comparison is zero against zero. The two moved-mark positions in each of the next $e$ cycles account for the $2e$ disagreements, with bits $10$ versus $01$. Set each pair to $00$ to obtain one datum within $e$ flips of each history. For any shorter duration $n\ge1$, use the common corrupted survivor prefix of length $n-1$. In each original word retain its first $n$ ticks and delete at the earlier of the original deletion address and the last tick. This produces the required prefix, with no increase in the number of errors.

The result gives a conditional readout guarantee for a finite gate history. Quantifying the cost of obtaining the three calibration measurements, or deriving a fixed short gate history from a spectral model, is a separate observation problem.

## Which early lags to measure when the density is exact

Suppose the density $13/324$ on this same history is known exactly. Among individual lags $1,\ldots,7$, lag four has the largest sharp absolute tolerance, $1/7290$. Among pairs from this set, the best choices are $(4,6)$ and $(4,7)$, with sharp common tolerance $2/8019$. The radius is strict in each case. The pair $(6,7)$ has radius $1/16038$ under exact density. Keeping one fewer lag reading reduces the best radius, but lag four alone identifies the period from exact readings.

To compute these radii write $L=324k$ and $W=13k$, with $1\le k\le11$. The target at lag $j$ is $2U_j/729$, where $U_j=14+2j$. At every rival $k\ne9$ an integer count $C_j$ incurs absolute error
$$
\left|\frac{2C_j}{324k}-\frac{2U_j}{729}\right|
=\frac{|9C_j-4kU_j|}{1458k}.
$$
Let $r_j(k)$ be the distance from $4kU_j$ to the nearest multiple of nine. Rounding independently at the measured lags gives the lower bound $\min_{k\ne9}\max_j r_j(k)/(1458k)$ on the common error needed to admit a rival. Each choice has ten rival multipliers. The tables give the radius and a minimizing $k$. At radius zero a rival already matches exactly.

| Lag | Radius | $k$ |
|---:|---:|---:|
| 1, 3 | $1/14580$ | 10 |
| 2 | $0$ | 1 |
| 4 | $1/7290$ | 5 |
| 5 | $0$ | 3 |
| 6, 7 | $1/16038$ | 11 |

| First lag | Second lag 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | $1/14580,\ 10$ | $1/14580,\ 10$ | $1/7290,\ 10$ | $1/5346,\ 11$ | $1/8019,\ 11$ | $1/8019,\ 11$ |
| 2 |  | $1/14580,\ 10$ | $1/7290,\ 5$ | $0,\ 3$ | $1/16038,\ 11$ | $1/16038,\ 11$ |
| 3 |  |  | $1/7290,\ 10$ | $1/5346,\ 11$ | $1/8019,\ 11$ | $1/8019,\ 11$ |
| 4 |  |  |  | $1/4860,\ 10$ | $2/8019,\ 11$ | $2/8019,\ 11$ |
| 5 |  |  |  |  | $1/5346,\ 11$ | $1/5346,\ 11$ |
| 6 |  |  |  |  |  | $1/16038,\ 11$ |

The rounded counts are realized simultaneously at each displayed $k$. For one lag $s$ with count $a$, take a run of length $s+W-a$ and $a-s$ singleton runs. For two lags $s<t$ with rounded counts $a,b$, divide $b-a$ by $t-s$, with quotient $h$ and remainder $v$. Take $h$ runs of length $t$, another run of length $s+v$ if $v>0$, and $a-s(h+\mathbf{1}_{v>0})$ singleton runs. Extend one length-$t$ run by $W-b$. These cases satisfy $h\ge1$, $W\ge b$ and nonnegative singleton counts. Follow each run by as many zeros as the largest measured lag, and put all remaining zeros at the end. There are at most $W$ runs, so the total length before padding is at most $8W<324k$. The final gap is uniquely longest and forces least period $324k$. No measured overlap crosses a zero gap. Each half-count is consequently the sum of the run lengths clipped at that lag.

For lag four the boundary occurs at $k=5,W=65,C_4=49$. For $(4,6)$ and $(4,7)$ use $k=11,W=143$ with respective counts $(108,127)$ and $(108,137)$. Each pair uses its own witness. These words force the strict budgets even when density is known exactly.

## Knowing the period without the density

If the least period is already known to be $p=2916$ but the weight is unrestricted, the sharp record duration is $(2e+2)p$, even when the first seven lag fractions are fixed at their exact targets. A single retained error requires $11664$ original ticks with exact period and seven lag fractions, compared with $8747$ when the weight is fixed as well.

For sufficiency, take two candidates of period $p$ and duration $kp$ for $k=2e+2$. Let the earlier and later deletion addresses differ by $M$. In the aligned survivors the shifted stretch has $M$ consecutive positions and contains at least $\lfloor M/p\rfloor$ of each residue. The unshifted positions contain at least $k-\lceil(M+1)/p\rceil$ of each residue. The lower bounds sum to $k-1$. Unless the words are rotations, each alignment has a disagreeing residue. The retained distance is therefore at least $k-1=2e+1$.

At $kp-1$ put singletons at $20+16i$ for $0\le i<56$, seven length-seven runs at $1000+30i$ for $0\le i<7$, and one length-seven run at $p-8,\ldots,p-2$. Extend the final run by marking $p-1$ to make the second word. All gaps have at least eight zeros and each word has a uniquely longest gap. Both have $C_j=56+8j$ for $1\le j\le7$. Their $C_8$ values are $112$ and $113$, and their weights are $112$ and $113$. Delete $p-1$ in the first cycle of both records. Exactly $k-2=2e$ differences survive, so the common record can divide them into $e$ flips per candidate. Taking retained prefixes gives ambiguity at all shorter durations. The lag readings certify agreement through seven, and the weight is the extra observation that excludes this ambiguity.

## Antipodal parity in place of labeled density

Suppose the least period $p=2916$ is known and the first seven mismatch fractions equal their targets. Compare the lag-$1458$ fraction of the same history to $56/729$, with an inclusive absolute error budget $\eta$. With one unlocated deletion and at most $e$ wrong retained labels, the sharp record duration is
$$
n=
\begin{cases}
(e+2)p-1,&0\le\eta<1/1458,\\
(2e+2)p,&\eta\ge1/1458.
\end{cases}
$$
The antipodal reading supplies the weight parity needed in the short-threshold proof. The numerical weight and the labeling orientation can remain unknown.

Write $A_j$ for the number of ordered one-to-one pairs at lag $j$, so $C_j=W-A_j$. At lag $p/2$ every such pair is counted twice, hence $C_{p/2}\equiv W\pmod2$. Since the lag fractions lie on the grid $2\mathbb{Z}/p$, an error strictly below $2/p$ around $56/729=224/p$ forces $C_{p/2}=112$ and even weight. Two nonrotational words of equal weight parity have positive even Hamming distances in both cyclic alignments. The calibrated upper bound therefore applies with fixed parity in place of fixed weight. The unconditional known-period bound gives the upper branch.

To attain the lower bound in the strict-error branch, modify both calibrated words before moving their last singleton. Shorten the run starting at $600$ from twelve slots to eleven. Remove the singletons at $20,29$ and place them at $1514,1523$, antipodal to the existing singletons at $56,65$. Each word then has weight $116$ and exactly two unordered antipodal pairs, so $C_{1458}=116-4=112$. The relocated singletons have distance greater than eight from every other mark. Shortening the run preserves its contribution at lags through eight. Thus the first seven fractions still match exactly and $C_8$ is $112$ versus $113$. Both words remain primitive because the zero gap ending at $p-10$ is uniquely longest. The only difference between the two modified words is still the singleton move from $p-2$ to $p-1$, so the same deletion-and-flip witness holds at $(e+2)p-2$.

For $\eta\ge2/p$, use the preceding unrestricted-weight witnesses. They have no antipodal one-to-one pair, so their antipodal half-counts equal their weights $112,113$. Both pass the error budget, including equality, and their corrupted records coincide at $(2e+2)p-1$. Taking retained prefixes proves failure at every shorter positive duration in both regimes. The readout must measure the antipodal fraction of the same bounded-period history.

## Two late readings identify the period without a density measurement

Take one periodic binary history with least period $p\le3644$. Assume its first seven uniform-phase mismatch fractions are exactly $2(14+2j)/729$. At lags $1458$ and $2916$, use target fractions $56/729$ and $0$, with inclusive absolute budgets $u,v\ge0$. The data force $p=2916$ precisely when
$$
\left\lfloor\frac{2187u}{2}\right\rfloor
+\left\lfloor\frac{2187v}{2}\right\rfloor <84.
$$
In particular a shared budget must be strictly below $28/729$. Separate budgets $u<1/1458$ and $v<56/729$ force both $p=2916$ and even weight. They give the $8747$-tick one-error threshold of the previous section without knowing the period or measuring the density separately.

The lag-one denominator forces $p=729k$, $1\le k\le4$. For $k=1,2$ both late shifts are periods, giving the error pair $(56/729,0)$. Period $729$ realizes the first seven targets by packing 14 isolated ones and two runs of seven, with seven zeros after each run and the remaining zeros at the end. When $k=3$ the two late shifts are opposite modulo $2187$, so their half-counts are equal, say $c$. For $0\le c\le84$ the two errors are $(2(84-c)/2187,2c/2187)$. Counts above 84 give errors no smaller than the pair at 84. The point $c=0$ represents the period-$729$ rival. A rival with $c\in\{0,\ldots,84\}$ fits both budgets exactly when $84-c\le\lfloor2187u/2\rfloor$ and $c\le\lfloor2187v/2\rfloor$. It remains to attain all positive counts at period $2187$.

Place separated run positions in a prefix of each of three blocks of length 729. A position contains a run of the same width in one, two or all three blocks, or zeros throughout the blocks that omit it. When a run appears in one or two blocks, its width contributes once to each late half-count. A run in every block contributes zero. Keep 42 singleton copies and six seven-run copies in total, so the early counts are $42+6j$ for $1\le j\le7$. With $m$ copies of one width and $h$ positions used in one or two blocks, take $r=(m-h)\bmod 3$ positions with two copies, $h-r$ positions with one copy and $(m-h-r)/3$ with three. For each of $m=42,6$ this is possible for $h=0$ and every $2\le h\le m$. Thus $c=a+7b$ can equal every integer from 2 through 84, already using $2\le a\le42$ and $b\in\{0,2,6\}$. Separate all positions in the prefix by seven zeros. Its length is at most 420.

For $c=1$ start from three repeats of a block with singleton positions $8i$ for $0\le i<14$ and two length-eight runs starting at 112 and 128. Mark position 120 in just the first block. For each early lag exactly one of its two neighbors is marked, so $W$ and $A_j$ each increase by one and the early half-counts are preserved. The late half-counts both increase to one. Every positive $c$ produces a word changed by shift 729. As the least period divides $2187=3^7$, this proves primitivity.

If $u<1/1458$, the only rival frontier point satisfying that budget has $c=84$. Excluding it is equivalent to $v<56/729$. At the forced period 2916, the first late reading supplies even parity as above. Exact late targets are attained by the even-weight pair from the previous section. At $u=1/1458$ the odd-weight construction from the unrestricted-weight case is also admissible even if $v=0$. At $v=56/729$ a period-$2187$ rival survives even if $u=0$. The two late readings require access to the same actual history across the declared delays.

## Reproduction

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O calibration-replay.rs -o /tmp/waist-calibration
/tmp/waist-calibration
```
