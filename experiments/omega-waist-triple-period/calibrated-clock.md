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

## The frozen RH kernel has a positive seven-lag fitting error

Let $K$ be the full arithmetic kernel, $M=K(0)$ its first Li mass, and $B(t)=M-K(t)$. Applying the [complete cosine-series identity](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelGlobalStrictPositivity.lean#L38) with the [frozen classical RH theorem](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Zeros/GRH.lean#L18) identifies $B(t)/M$ with the deficit of the full normalized spectral reading. On a fixed reversible edge with deficit $D$, a lag with mismatch fraction $q$ has expected deficit $Dq$ under uniform phase. Direct calibration asks whether $B(jh)/(MD)$ matches the seven prescribed fractions $q_j=(28+4j)/729$ at the same step $h$. [Fixed-edge readout and target fractions](https://github.com/the-omega-institute/trureturing-books/blob/fd81fbd3217a8fae5bcc6cdbe1a653dae47e72ab/books/omega-unification/en/appendix-a-native-rh-waist-finite-spacing.md#sec-waist-finite-spacing-period-729)

**Theorem.** For each $0<D\le1$, the unique step minimizing $\max_{1\le j\le7}|B(jh)/(MD)-q_j|$ over $0<h\le1/10$ is the solution $h_D\in(0,1/3000)$ of
$$
B(h_D)+B(7h_D)=MD\,\frac{88}{729}.
$$
The optimal error is $E(D)=32/729-B(h_D)/(MD)$. The first and seventh residuals are $-E(D)$ and $+E(D)$, and the five interior residuals lie strictly between them. The error decreases strictly with $D$. For the guarded reversible-edge family with $1/2<D<1$ and deficits approaching one, the sharp uniform lower bound is the infimum $E(1)$, with
$$
\frac{2369}{100000}<E(1)<\frac{2384}{100000}.
$$
The interval of steps includes the entire range $7h<\log 2$ in which all seven samples precede the first prime-power contribution.

### Proof

The frozen mass bounds give $0<M<1/20$. The cusp estimates, with $c=(\gamma_{\mathrm E}-1+\log(2\pi))/2$, are
$$
A(t)=\tfrac12\log(1/t)-c,\quad
B(t)=tA(t)-R(t),\quad |R(t)|\le2t^2,\quad |R'(t)|\le4t
\qquad(0<t\le1/2).
$$
The derivative estimate is the bound on the derivative of the remainder used in the proof of the quadratic estimate. The rational comparisons below use $0<c<3/4$, $31/5<\log500$, $8<\log3000<9$, $1<\log7<39/20$, and $\log10>2$. The rational calculation at the end verifies these bounds and $\log2<7/10$. [Positive mass](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L95) · [Upper mass bound](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/RobinActualWeightedBound.lean#L277) · [Remainder and derivative estimates](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean#L317)

For $0<t\le7/500$, we have $A(t)>5/4$ because $\log(500/7)>4$. Hence $B'(t)\ge A(t)-1/2-4t>0$. Continuity at zero and $B(0)=0$ make $B$ strictly increasing on $[0,7/500]$. At $h=1/3000$, $A(h)>13/4$ and $A(7h)>91/40$. Thus
$$
B(h)+B(7h)>
\frac{1}{3000}\left(\frac{13}{4}-\frac{2}{3000}
+7\left(\frac{91}{40}-\frac{14}{3000}\right)\right)
>\frac{88}{20\cdot729}.
$$
Since $MD<1/20$, strict increase proves existence and uniqueness of the balanced step in $(0,1/500]$ and locates it below $1/3000$.

For $0<h\le1/3000$ the quadratic remainder bound gives
$$
\frac{B(7h)-4B(h)}{h}\ge 3A(h)-\tfrac72\log7-106h>0,
$$
where the last step uses $3(13/4)>(7/2)(39/20)+106/3000$. At the balanced step this gives $B(7h_D)/(MD)>(4/5)(88/729)$ and $0<E(D)<q_1$. To control the interior residuals, put $h=h_D$. For $0<t\le7h$,
$$
B'(t)\ge A(7h)-\tfrac12-28h,\qquad
\frac{B(7h)}{14h}\le \tfrac12(A(7h)+14h).
$$
The lower derivative bound exceeds the right side since $A(7h)>5/4>1+70h$. After division by $MD$, each adjacent pair of lag deficits differs by more than $B(7h)/(14MD)>4/729$. The target differences equal $4/729$. This gives strict increase of the seven residuals at $h_D$, so the two endpoint errors attain the maximum.

For $0<h<h_D$, the first residual is strictly smaller than $-E(D)$. For $h_D<h\le1/500$, the seventh is strictly larger than $E(D)$. For $1/500\le h\le1/10$ use the concave lower bound $B(h)\ge h(A(h)-2h)$, whose second derivative is $-1/(2h)-4$. At $1/500$ this lower bound exceeds $(31/10-3/4-2/500)/500$. At $1/10$ it exceeds $(1-3/4-2/10)/10$. Both rational values exceed $64/(20\cdot729)$. Thus the first reading satisfies $B(h)/(MD)>2q_1$ on this interval and its error exceeds $q_1>E(D)$. This proves the global minimization and uniqueness on the stated step range.

For monotonicity in $D$, write $\beta=\tfrac12\log7$ and $\mathcal L(t)=tB'(t)/B(t)$ for $0<t\le7/3000$. From the remainder estimates,
$$
\mathcal L(t)=1-\frac{1/2+R'(t)-R(t)/t}{A(t)-R(t)/t}.
$$
The numerator and denominator bounds below are positive. At $h\le1/3000$ the fraction subtracted at $7h$ is at least $(1/2-42h)/(A(h)-\beta+14h)$ and the fraction subtracted at $h$ is at most $(1/2+6h)/(A(h)-2h)$. Cross multiplication subtracting the second cross product from the first gives
$$
\beta/2-8h-48hA(h)+6h\beta>0.
$$
Indeed $\beta>1/2$ and $hA(h)\le\tfrac12 h\log(1/h)<9/6000$ since $h\log(1/h)$ increases on this range. Hence $\mathcal L(7h)<\mathcal L(h)$ and the derivative of $\log(B(7h)/B(h))$ is $(\mathcal L(7h)-\mathcal L(h))/h<0$. The balanced step $h_D$ increases continuously with $D$ by strict increase and continuity of $B(h)+B(7h)$. The formula
$$
E(D)=\frac{32}{729}-\frac{88/729}{\,1+B(7h_D)/B(h_D)\,}
$$
then gives strict decrease and shows that $E(1)$ is the limit as admissible deficits approach one.

### Rational bounds for the limiting error

Use $0.5772155<\gamma_{\mathrm E}<0.5772161$, $3.141592<\pi<3.141593$, and $M=2+\gamma_{\mathrm E}-\log(4\pi)$. For each log argument $x\ge1$, write $x=2^k y$ with $1\le y\le2$ and use $z=(y-1)/(y+1)$ to evaluate $\log y$. Use $z=1/3$ for $\log 2$. The tail after the terms $i=0,\ldots,15$ of $2\sum_i z^{2i+1}/(2i+1)$ lies between zero and $2z^{33}/(33(1-z^2))$. [Euler constant bracket](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Arith/GoldenResource/RobinRationalBasis.lean#L466) · [Mass identity](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/ZeroData/ActualReciprocalSquareBounds.lean#L326)

With $a=273/10^6$ and $b=275/10^6$, substituting the logarithm bounds and $|R(t)|\le2t^2$ gives the following outward-rounded endpoints.

| Quantity | Lower | Upper |
|---|---:|---:|
| $B(a)+B(7a)$ | 0.00554894 | 0.00556385 |
| $88M/729$ | 0.00557588 | 0.00557600 |
| $B(b)+B(7b)$ | 0.00558150 | 0.00559664 |

Thus $a<h_1<b$. Use the same rational bounds for $B(a)$, $B(b)$ and $M$ in $32/729-B(b)/M<E(1)<32/729-B(a)/M$ to obtain the stated interval. The error is in units of mismatch fraction. In normalized spectral-deficit units it is $D$ times the mismatch-fraction error for each fixed edge. The result quantifies the gap between the rational targets and direct sampling of the full kernel at a common short step. The period and parity theorem above uses measured fractions of a single periodic gate history.

## Seven readings of the full kernel can calibrate a different clock

Take $h=2033/4000000$ and the guarded edge with launch parameter $s=27/50$. Its deficit is
$$
D=\frac{1+3s+3s^2}{2(1+s+s^2)}=\frac{8737}{9158}.
$$
Use the spectral readings $v_j=B(jh)/(MD)$ as the seven targets. If the actual lag fractions of a single binary history of least period $p\le3644$ are within $0.00012$ of all seven $v_j$, then $p=2916$ and its half-counts are $(52,92,128,161,192,221,249)$. Two explicit primitive histories on the guarded edge have errors strictly below $0.000085$. With a separate reading of the same history at lag $1458$ within a strict $1/1458$ of $125/729$, the sharp one-deletion, $e$-error recovery duration is $(e+2)2916-1$. For $e=1$ it is $8747$. [Guarded edge and deficit formula](https://github.com/the-omega-institute/trureturing-books/blob/fd81fbd3217a8fae5bcc6cdbe1a653dae47e72ab/books/omega-unification/en/appendix-a-native-rh-waist-finite-spacing.md#sec-waist-finite-spacing-periodic-recovery)

### Certified spectral readings and period separation

All seven samples are below $\log2$. Write $y=\exp(-t/2)$, $x=y^2$. The trivial-zero coefficient at index $n\ge1$ is $1/(2n)-1/(2n+1)$. Summing the two power series gives $T(t)=1-\log(1+x)-(x^{-1}-1)\log((1+x)/(1-x))/2$. Substitute it in the prime-free formula for $K(t)$ and use $M=2+\gamma_{\mathrm E}-\log(4\pi)$ to get
$$
B(t)=(1+\gamma_{\mathrm E})(1-1/y)+t/y
 +(1-y)(1-\log(4\pi))+y\log((1+x)/2)
 +\frac{1-x}{2y}\log((1+x)/(1-x)).
$$
This expression uses the full kernel at the seven positive times. [Trivial-zero coefficients](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/TrivialZeroLaplace.lean#L23) · [Prime-free formula](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean#L80)

The following integer endpoints enclose $10^7v_j$. To reproduce them, use the same bounds for $\gamma_{\mathrm E},\pi$ and logarithms as above, using $\log z=-\log(1/z)$ when $z<1$. For $y$, use the alternating series for $\exp(-t/2)$ through degree eight and subtract the absolute degree-nine term for its lower endpoint. Substitute the intervals in the displayed formula in the written order, take $x=y^2$, and divide by $MD$. Rational arithmetic also works with outward rounding of interval operations to the mesh $10^{-21}$.

| $j$ | Lower $a_j$ | Upper $b_j$ | Forced $C_j$ at $p=2916$ |
|---:|---:|---:|---:|
| 1 | 355816 | 355825 | 52 |
| 2 | 631793 | 631807 | 92 |
| 3 | 877699 | 877718 | 128 |
| 4 | 1104112 | 1104135 | 161 |
| 5 | 1316056 | 1316083 | 192 |
| 6 | 1516491 | 1516522 | 221 |
| 7 | 1707372 | 1707407 | 249 |

For a trial period $1\le p\le3644$, a permissible integer half-count must lie in
$$
\left[
\left\lceil\frac{p(a_j-1200)}{2\cdot10^7}\right\rceil,\
\left\lfloor\frac{p(b_j+1200)}{2\cdot10^7}\right\rfloor
\right]
$$
for every $j$. The integer replay checks that only $p=2916$ passes, with the intervals equal to the seven singletons in the table. It checks also that $2C_j/2916$ lies within $0.000085$ of both spectral interval endpoints for every $j$, so the constructed words satisfy the actual spectral tolerances.

### Realizing the readings and recovering the profile

Pack runs of widths $1,\ldots,7$ in multiplicities $(12,4,3,2,2,1,28)$ and separate each by at least seven zeros, including at the cyclic join. Then $C_j=\sum_{k=1}^7 n_k\min(j,k)$ for $j\le7$ because no pair of ones crosses a separating gap. Extend one width-seven run to width eight so the total weight is 250 while the first seven counts stay fixed. Reserve two of the singleton runs, and pack all the others from address 40 with exactly seven zeros after each run. Put the two reserved singletons at $p-10,p-2$ in the first word and at $p-10,p-1$ in the second. All marks fit in a cyclic interval shorter than $p/2$, so neither word has an antipodal pair and $C_{1458}=250$ in both. The spectral constraints already force least period $p$. Lag eight has half-count 200 in the first word and 201 in the second because the two reserved marks are eight apart only in the first word.

In any compatible history the separate lag-$1458$ reading fixes $C_{1458}=250$ by grid spacing, hence the weight is even by the antipodal parity argument above. The equal-parity upper bound then applies with these spectral targets. At duration $(e+2)p-2$, delete the moved singleton in the first cycle of each word. The only shifted comparison is zero against zero. The next $e$ cycles each contribute two disagreements, which can be divided as one flip per candidate per cycle. Taking prefixes proves ambiguity at shorter positive durations. This proves sharpness inside the new calibration class. The seven numerical targets come from the full RH kernel. The antipodal reading is a separate observation on the gate history, and the construction gives actual periodic witnesses for that observation.

## The full kernel calibrates both period and parity

Use the original reversible edge with launch parameter $s=1853/3000$, deficit $D=35977827/35985218$, and step $h=6391/25000000$. These values give $0<s<(\sqrt5-1)/2$, so the strict guard holds. Define $v_j=B(jh)/(MD)$ with the same full RH kernel as above. If a single binary history with least period at most $3644$ has uniform-phase mismatch rates within the eight inclusive budgets below, then its least period is $2916$ and its weight is even. The bound on the maximum retained-label error is $e\ge0$ errors, and the record contains exactly one deletion of unknown address. The sharp number of original ticks needed to recover the full lag profile is $(e+2)2916-1$, which is $8747$ for $e=1$.

### Spectral enclosures and joint integer test

All eight times, including $1458h=4659039/12500000$, lie below $\log2$. Thus the preceding prime-free formula applies to the full kernel at every sample. The same rational logarithm, exponential, $\gamma_{\mathrm E}$ and $\pi$ bounds give the following enclosures. Write $S=10^7$, so that $Sv_j\in[a_j,b_j]$ and the budget is $u_j/S$.

| Lag $j$ | $a_j$ | $b_j$ | $u_j$ | Forced $C_j$ |
|---:|---:|---:|---:|---:|
| 1 | 189784 | 189789 | 2400 | 28 |
| 2 | 341224 | 341232 | 1900 | 50 |
| 3 | 478207 | 478218 | 2100 | 70 |
| 4 | 605810 | 605824 | 2400 | 88 |
| 5 | 726445 | 726460 | 700 | 106 |
| 6 | 841531 | 841549 | 2300 | 123 |
| 7 | 952007 | 952027 | 1500 | 139 |
| 1458 | 9176926 | 9177148 | 350 | 1338 |

For every trial length $p$ through $3644$, retain it if every interval
$$
\left[\left\lceil\frac{p(a_j-u_j)}{2S}\right\rceil,
      \left\lfloor\frac{p(b_j+u_j)}{2S}\right\rfloor\right]
$$
is nonempty. The replay finds just $p=2916$ with the singletons in the table. It also gives the same period and antipodal count using either of the six-lag sets $\{1,2,3,5,7,1458\}$ or $\{1,2,4,5,7,1458\}$, with the same budgets. At that length all eight fractions $2C_j/p$ lie within $(u_j-120)/S$ of both endpoints of their spectral enclosures. This verifies the actual budgets for any word realizing those counts. The antipodal pairs of ones contribute an even number to the overlap, so even $C_{1458}=1338$ forces even weight. Both the early and antipodal references are values of the same full kernel at the same step and deficit. The test acts on the measured fractions of one gate history. Either six-lag set gives the same sharp recovery duration, since the upper bound uses only period and parity, and the witnesses below pass all eight tests.

### Two actual histories and the recovery boundary

The successive slopes of the first seven counts are $(28,22,20,18,18,17,16)$, so these counts are $\sum_{k=1}^7 n_k\min(j,k)$ for run multiplicities $(6,2,2,0,1,1,16)$. Reserve two singletons, and increase the length of the last width-seven run by $1338-139=1199$. This preserves the first seven contributions and raises the total weight to $1338$.

Pack the remaining runs in increasing order of width, with the extended run last. Number them from zero and project both half cycles to the same interval $[0,1458)$. Starting at projected address $40$, give each run of size $w$ a slot of length $\max(w,7)$ and advance to the next slot. Place even-numbered runs in the first half and odd-numbered runs in the second. The 26 slots end at address $1421$ on the projected interval. In each half, two successive packed runs are separated by at least the seven addresses of the intervening slot. No occupied positions from opposite halves have the same projected address.

Place the two reserved singletons at positions $p-10,p-2$ in the first word and $p-10,p-1$ in the second. Their projected addresses exceed $1421$, and the cyclic joins preserve the seven-zero separation. Thus the clipped run counts apply at lags $1,\ldots,7$. The halves still have disjoint projected occupancies, giving $C_{1458}=1338$. The finite test forces each word to be primitive. Lag eight gives half-counts $125,126$ respectively: the moved singleton forms a pair at distance eight with the other reserved singleton only in the first word. Reading each bit as one endpoint of the guarded edge gives an actual reversible path. Consecutive changes use inverse moves, and a common uniform origin on the cycle gives the stated mismatch fractions.

For the upper bound use the equal-parity argument in the antipodal section. At duration $(e+2)p-1$, two compatible nonrotational words have at least $2(e+1)-1>2e$ disagreements after aligning deletions. For the lower bound use the two packed words at duration $(e+2)p-2$. Delete the moved singleton in the first cycle of each word. The single intervening comparison is zero against zero. The next $e$ cycles each contribute two disagreements and the partial last cycle ends before either differing address. Assign one flip per candidate per pair to get the same retained record. Prefixing both histories and the common record gives ambiguity at every shorter positive duration, using the last available address as deletion if the original one lies beyond the prefix.

The finite period cap matters. Repeat either witness $k\ge58$ times and flip a single label at one address in the repeated word. Any lag fraction changes by at most $2/(2916k)<120/S$, so the new word still passes. Its least period is $2916k$. For a shift that changes the original witness, the repeated words disagree at at least $2k$ positions before the flip, and at most two disagreements can be removed. For a shift that fixes the repeated word, the two one-site changes occupy distinct positions unless the shift is zero modulo $2916k$. Hence arbitrarily large primitive periods pass the same eight tolerances.

## How much accuracy the late reading needs

Keep the step and edge of the preceding construction. Keep the early budgets fixed and write $v=v_{1458}$. For all seven early lags or for $\{1,2,4,5,7\}$, the first rival enters at the inclusive late error budget
$$
\frac{3158}{3441}-v.
$$
For $\{1,2,3,5,7\}$ it enters earlier, at $2678/2918-v$. These thresholds are respectively between $0.000048660$ and $0.000048664$, and between $0.000044079$ and $0.000044083$. More precisely, if the late budget is at least $v-2676/2916$ and strictly below the applicable rival threshold, then the data are feasible and force the same period and parity as before. A smaller budget leaves no compatible history. At equality the rival period is actually attained. These claims use the same phase-mismatch units and the same cap $3644$.

Use the enclosure
$$
\frac{91770780259}{10^{11}}<v<\frac{91770780557}{10^{11}}.
$$
The calculation tightens the constant bounds used above. For Euler's constant use $n=2^{16}$ and subtract the bracket $[1/(2(n+1)),1/(2n)]$ from the harmonic sum minus $16\log2$. Accumulate each harmonic summand with lower and upper rounding at mesh $10^{-21}$. For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$, with 18 terms and the next-term bound in each alternating series. Use the same log and exponential bounds and the same order of substitution in the deficit formula. [Harmonic remainder bound](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Arith/GoldenResource/RobinRationalBasis.lean#L412)

Use the earlier enclosures for the early coordinates. Up through late budget $0.00005$, the integer scan gives the following possible pairs of length and lag-$1458$ half-count.

| Early lags | Pairs allowed by the integer enclosures |
|---|---|
| $1$ through $7$ | $(2916,1338)$, $(3441,1579)$ |
| $1,2,3,5,7$ | $(2916,1338)$, $(2918,1339)$, $(3441,1579)$ |
| $1,2,4,5,7$ | $(2916,1338)$, $(3441,1579)$ |

Both rival fractions lie above the enclosure for $v$, with $2678/2918<3158/3441$. The target-period fraction $2676/2916$ is below it, and its error is smaller than both rival errors. This proves the claimed thresholds once the rivals are realized. The paired witnesses of the preceding section supply the target-period feasibility.

For the length-$3441$ rival, retain the band $(13i\bmod3441)<1742$. It has thirteen runs, indexed from zero in increasing address. In run $j$ of length $w$, put $k=(j+1)\bmod13$. Let $s=(1,1,1,1,1,1,1,2,2,2,3,4,5,6)$ with indices from zero. If $k<7$, replace the run by three runs of widths $s_k,w-s_k-s_{13-k}-14,s_{13-k}$ separated by seven zeros. Otherwise split it into two runs of total width $w-7$, with the first of width $\lfloor(w-7)/2\rfloor$ and seven zeros between. The resulting cyclic word has half-counts $(33,59,82,104,125,145,164)$ at the seven early lags and $1579$ at lag $1458$.

For length $2918$, use halves of length $1459$. Pack run multiplicities $(6,2,2,0,1,1,16)$ in alternating halves, starting at projected address eight. Extend the last width-seven run by $1200$ and use a slot of width $\max(w+1,7)$ for a run of actual width $w$. The slots end at projected address $1420$. Their extra zero separates occupied slots even when the projection of one half is shifted by one site, as happens at lag $1458=1459-1$. Its early counts equal those of the length-$2916$ witnesses and its lag-$1458$ half-count is $1339$. For both rivals the replay checks every cyclic shift for primitivity, the actual half-counts, and the applicable early budgets against both endpoints of each spectral interval. The length-$2918$ word is used with the five early lags that include lag three. These are actual guarded-edge witnesses at the respective first rival thresholds.

## What the damaged record can certify about calibration

Even with known least period $p=2916$ and all seven early spectral budgets satisfied, a single damaged record cannot in general certify the late spectral calibration at duration $(2e+2)p-1$. In this class the sharp duration for recovering the lag profile is $(2e+2)p$, equal to $11664$ for one permitted error. The earlier common-period upper bound applies with unrestricted weight. At that duration the recovered profile also decides the late-budget test without additional readings.

For the lower bound pack runs with multiplicities $(6,2,2,0,1,1,15)$ of widths one through seven starting at projected address $40$, using the same alternating-half placement, and extend the last packed run by $1199$. The slots end at $1428$. Add a run of width seven at addresses $p-8,\ldots,p-2$. Extend that last run by one position, at $p-1$, to obtain the second word. Both words have period $p$ and the same seven early half-counts as the calibrated words. Their projected occupancies lie in disjoint slots across the halves, including the added run after projected address $1428$. Their weights and antipodal half-counts are $1338$ and $1339$, respectively. Thus the first satisfies the late budget $0.000035$ and the second fails it. At lag eight the counts are $127$ and $128$. The replay verifies both least periods, the counts and the early budgets.

At length $(2e+2)p-1$, delete address $p-1$ from each first cycle. Exactly $2e$ disagreements remain. A common retained record chooses each candidate's value at half of those positions. It obeys the budget of each candidate while their lag profiles and late test verdicts differ. Taking retained prefixes, with a deletion capped at the last address of each original prefix, proves ambiguity at every smaller positive duration. The $8747$ result uses the independent promise that the same history passes the late spectral calibration. The longer result applies with specified period and the early readings alone and determines the late test from the damaged record itself.

## One late spectral reading is enough with a different clock

A single lag suffices when the clock step and edge are chosen for that reading. Take $s=1/2$ on the guarded reversible edge, so $D=13/14$, and set $h=322587681/10^{13}$. Write $v=B(1458h)/(MD)$ and use the same original period cap $3644$. The exact range of budgets that admit a word and force least period $2916$ and even weight is
$$
v-\frac{2756}{2916}\ \le\ \epsilon\ <\ \frac{3290}{3481}-v.
$$
The lower endpoint lies between $2.0\cdot10^{-10}$ and $3.1\cdot10^{-10}$, and the upper endpoint lies between $3.937\cdot10^{-7}$ and $3.940\cdot10^{-7}$. Thus an inclusive budget of $10^{-7}$ works. The sharp recovery length inside this calibration class for one unlocated deletion and at most $e$ wrong labels is again $(e+2)2916-1$. No early lag measurements are assumed.

The time $1458h$ is less than $\log2$. The same rational evaluation as in the preceding sections uses the harmonic sum with $n=2^{20}$ and the subtraction of $[1/(2(n+1)),1/(2n)]$ after subtracting $20\log2$. With the earlier $\pi$, logarithm and exponential bounds, this gives
$$
9451303157399/10^{13}<v<9451303157496/10^{13}.
$$
For a trial period $p$ write $g=\gcd(p,1458)$. Translation by $1458$ gives $g$ cycles, each of length $p/g$. On each cycle the number of mismatches is twice the number of transitions from one to zero. Consequently the half-count $C$ is an integer at most $g\lfloor p/(2g)\rfloor$. Retain the intersection of this integer range with
$$
\left[\left\lceil p(v-\epsilon)/2\right\rceil,
      \left\lfloor p(v+\epsilon)/2\right\rfloor\right].
$$
The integer replay uses the rational enclosure endpoints and scans $1\le p\le3644$ at $\epsilon=4\cdot10^{-7}$. Only $(p,C)=(2916,1378),(3481,1645)$ survive. In particular a numerical candidate with period $1458$ is excluded by the cycle bound, since the measured shift would be the identity. The target-period fraction is below $v$, and the rival fraction is above $v$ with larger absolute error. The narrow tolerance range follows once the two candidates are realized. At $p=2916$ the count $1378$ forces even weight since the shift is antipodal.

For the rival of period $3481$, mark the addresses $2i\cdot1458\bmod3481$, for $0\le i<1645$. The step $1458$ generates the cyclic group since $\gcd(1458,3481)=1$. In its order these marks occupy every other position of a consecutive arc of length $3289$, hence no mark is matched by its translate at lag $1458$. Thus its half-count is $1645$. Translation by any period in the cyclic group has to preserve this marking set. Since $\gcd(1645,3481)=1$, the order of such a translation must be one, proving primitivity. This word meets the budget at the rival endpoint.

For the target length $p=2916$, mark the long interval starting at address $40$ of width $1374$, together with $p-27,p-18,p-10,p-2$. In a second word move the last singleton to $p-1$. Neither word has an antipodal pair because the projections of the four singleton sites lie outside the long interval. Both have weight and antipodal half-count $1378$, making the target feasible at the lower budget endpoint. The unique long run forces least period $2916$. At lag eight the counts are $10,11$ respectively. These two words give the same one-deletion and $e$-flip collision as the earlier moved-singleton construction at length $(e+2)p-2$. Their common period and even weight also satisfy the earlier upper-bound argument. This proves the exact recovery length throughout the stated budget interval. This calibration uses the full RH kernel as the reference for one actual same-history lag fraction, under the prescribed finite period cap.

## The primitive-word range determines the optimal single reading

For the fixed lag $r=1458$ and period cap $3644$, the supremum of inclusive absolute error budgets that can admit a history and force least period $2916$ with even weight is
$$
\frac{9}{10630274}=8.4663857206\ldots\mathbin{\times}10^{-7}.
$$
Take the guarded edge of deficit $13/14$ and select the step by the full RH kernel so its lag-$1458$ target is $10615693/10630274$. The viable budgets at that center run from $725/7749469746$ inclusive to the displayed supremum exclusive. An actual word of each of the periods $3643$ and $2918$ reaches the upper endpoint. If the clock step is required to be rational, $36429925112/10^{15}$ on the same edge already permits an inclusive error of $8.4\times 10^{-7}$. The sharp one-deletion, $e$-error recovery length for these calibrated histories remains $(e+2)2916-1$.

### Which counts come from primitive words

Let $p\ge1$ and $r\ge0$ be arbitrary integers. Write $g=\gcd(p,r)$ and $m=p/g$. A binary word of least period $p$ can give exactly the following half-counts at lag $r$:
$$
\{0\}\quad(m=1),\qquad
[1,g\lfloor m/2\rfloor]\cap\mathbb Z\quad(m=2\text{ or }m>1\text{ odd}),
\qquad
[1,gm/2-1]\cap\mathbb Z\quad(m>2\text{ even}).
$$
The cycles of the shift by $r$ are the classes modulo $g$. Each has length $m$ and contributes at most $\lfloor m/2\rfloor$ transitions from one to zero. Count zero implies that the shift fixes the word, hence $m=1$. Saturation when $m$ is even implies that the shift exchanges both labels at every site. Its square fixes the word, which for a primitive word requires $m\le2$.

For $m=1$, a singleton mark gives period $p$. At $m=2$ the saturated count $g$ comes from one contiguous block of $g$ ones and $g$ zeros, which is primitive. For the rest, put $H=\lfloor m/2\rfloor$. To give one class count $c$, mark precisely the positions $0,2,\ldots,2c-2$ in its $r$-step cyclic order. Every marked site contributes one down-transition. When $0<c<m/2$, the class word is primitive because its exterior gap of zeros is uniquely longest. Complementing a class word preserves its count and period.

To get total $C$, assign count $H$ to the first $k=\lfloor C/H\rfloor$ classes, the nonzero remainder to the next class if present, and zero to the rest. A nonzero remainder is unique among the class counts, so a period must fix that class. If the remainder is zero and $m$ is odd or $m=2$, a proper nonempty block of full classes has a unique start and each full class is primitive. If every class is full and $m$ is odd, complement one full class. Its weight $H+1$ distinguishes it from every other class of weight $H$. The saturated $m=2$ case was handled separately. For even $m>2$ and zero remainder, the excluded saturation ensures that there is a first empty class after the full ones. Transfer one unit of count from the last full class to that empty class. The resulting two partial counts $H-1$ and $1$ distinguish them, except when $H=2$. In that case complement the receiving class so its weight is three and the other partial class has weight one. This again gives a primitive class fixed by every period. In each case a period fixing a class is a multiple of $g$, and every translation within that class is a power of the shift by $r$. Primitivity within that class therefore forces the period to be a multiple of $p$.

### Optimizing the spectral target

At the target period $p=2916$, the measured shift is antipodal and the half-count $C$ satisfies $C\equiv w\pmod2$ for weight $w$. An accepted history of the desired kind must therefore have fraction $x=2C/2916$ for some even $C$ between $2$ and $1458$. For each such $x$, take as rivals the fractions of all primitive words with different periods up to $3644$, using the exact range above. A rival at $x$ prevents any feasible budget from separating that target. Otherwise let $a<x<b$ be the nearest rival fractions on the two sides. They exist because the constant word gives zero and the primitive word $1100$ gives one at $r=1458$. This also excludes $x=1$ from consideration.

Any closed tolerance interval that contains $x$ and excludes every rival must lie inside $(a,b)$. Its radius is strictly below $(b-a)/2$, with the largest limiting radius at center $(a+b)/2$. This bounds every spectral target since it bounds arbitrary real centers. For a rival period $q$, only the floor and ceiling of $qx/2$, clamped to its attainable integer range on the respective sides, can contribute to $a,b$. The Rust replay enumerates all target even counts and rival periods and compares the widths by integer cross products. Its maximum uses $C=1456$ and endpoints
$$
a=\frac{3638}{3643},\qquad b=\frac{2914}{2918}.
$$
Both endpoints are attained by the class constructions with respective half-counts $1819$ and $1457$. Their midpoint and half-gap are the values stated above. At the midpoint the distance to $x=1456/1458$ is $725/7749469746$. The closest other fraction at period $2916$ lies a grid step $1/1458$ from $x$. Every budget in the stated interval excludes those fractions as well.

For spectral realization use $D=13/14$ and the same $B(t)/(MD)$ formula as in the preceding section. At $t=0.0531148308$ it is below the midpoint and at $t=0.0531148309$ it is above. The rational enclosures, with denominator $10^{13}$, are $[9986283513255,9986283513358]$ and $[9986283521482,9986283521584]$. Both times are less than $\log2$, so the formula applies and is continuous between them. Take any crossing time and divide by $1458$ to obtain the step. At the stated rational step the enclosure is $[9986283514349,9986283514452]/10^{13}$, which gives the claimed rational-step budget by direct interval comparisons with $a,x,b$. The enclosures use the preceding $2^{20}$ harmonic bound and the same rational exponential, logarithm and $\pi$ bounds. The integer replay takes these enclosures as inputs.

### Recovery witnesses at the optimal count

Put $p=2916$ and $H=1458$. Start with marks on $[0,H)$ and clear $H-20,H-10,H-2,H-1$. Add marks at $p-10,p-2$ in the first word and at $p-10,p-1$ in the second. Opposite halves have disjoint projected marks, so both words have weight and antipodal count $1456$. The unique long run beginning at zero makes each primitive. Lag eight gives half-counts $9,10$ respectively: the terminal singleton moves away from the previous singleton at $p-10$, and its forward distances to marks near the cyclic join change by the same total overlap in both words. The replay checks both lag-eight counts directly.

At duration $(e+2)p-2$, delete the moved singleton from the first cycle of each word. The intervening comparison is zero against zero, and the next $e$ full cycles each give two discrepancies. The last partial cycle ends before either moved mark. One flip per cycle can be assigned to each candidate to obtain a common retained record, and prefixes give the shorter ambiguities. The earlier equal-parity argument supplies the matching upper bound. Thus even at the optimal center the spectral calibration specifies a condition on an observed lag fraction of one actual gate history, with the same sharp recovery length.

### Why a single reading must be antipodal

Suppose $p$ is a multiple of four. For any lag of order other than two, every attainable half-count has both weight parities among primitive words of period $p$. At order one, use a single mark or a contiguous pair. Their half-count is zero. At odd order $m>1$, consider the class assignment from the capacity proof. A distinguished class of nonzero count can be complemented, preserving its count and primitivity but reversing the total parity. A proper block of full classes is distinguished by its start, so complementing the first full class also works in that case. If all classes are full, compare complementing just the first class with complementing the first two. There are at least four classes since $g$ is divisible by four. Each complemented block is proper and determines the start, and the weights differ by one.

At even order $m>2$, the same assignment has a nonempty partial class of count $0<c<m/2$ after transferring one unit of count if necessary. Add a mark at position $2c-1$ of that class in its $r$-step order. This extends its last run of ones by one, preserving the down-transition count and reversing the total parity. The exterior zero gap shortens to $m-2c\ge2$ and stays uniquely longest, so the class remains primitive. If there is only one partial class, or two with different counts, it is distinguished by its count. In the exceptional order-four case with two count-one classes, use a singleton in the first and either a complemented singleton of weight three or an adjacent pair of weight two in the second. The two classes are distinguished by their weights and the total parities differ. In all cases the argument that a period must fix a primitive class ensures that the whole word keeps least period $p$.

Consequently only an antipodal lag can force even weight from a single mismatch fraction at $p=2916$. This remains necessary even when a spectral reference forces the period and the half-count numerically. For the antipodal shift the parity is exactly that of the half-count, as used above.

## Trading a longer observation lag for a larger error budget

Allow the single sample at any positive lag. The parity result forces $r\equiv1458\pmod{2916}$ for any feasible calibration. In the same period cap $3644$, the supremum of feasible inclusive error budgets that force least period $2916$ and even weight is
$$
\frac{1}{401120}=2.493019545\ldots\mathbin{\times}10^{-6}.
$$
The smallest lag at which budgets can approach this supremum is $234277726573367233276420890$ ticks. The 8747-tick recovery threshold counts the damaged record after calibration. Two sites used by a calibration at this lag are $r$ ticks apart in the history.

Every such $r$ is twice an odd integer. If a rival period $q$ is divisible by four, its shift order modulo $q$ is a multiple of four. The exact primitive range is then $1,\ldots,q/2-1$. Also zero and one are always rival fractions, at periods one and four respectively. With these unavoidable rivals, the cross-product scan has two widest gaps of equal size:

| Target half-count | Lower rival | Upper rival | Midpoint |
|---:|---:|---:|---:|
| $416$ | $311/1090$ | $105/368$ | $114449/401120$ |
| $1042$ | $263/368$ | $779/1090$ | $286671/401120$ |

The endpoints in either row are actual fractions at periods $736$ and $2180$. Each half-gap equals $1/401120$. No other target even count has an equally wide available gap. For the two selected counts the opposite parity fractions at period $2916$ are outside the respective gaps.

For each gap the replay lists the periods $q$ not divisible by four whose raw grids have a point strictly inside. It tests $\lfloor aq/2\rfloor+1\le\lceil bq/2\rceil-1$ for its endpoints $a,b$. For these periods the shift order is odd. In the lower gap the fractions are below $2/3$, so any odd order at least three attains the interior counts by the primitive-word range. Suppression therefore requires order one, equivalently $q\mid r$. In the upper gap the fractions lie strictly between $2/3$ and $4/5$. Order one or three suppresses every interior count, while every odd order at least five attains them. Suppression there requires $q\mid3r$.

Write $r=1458k$ with $k$ odd. For the lower gap the least feasible $k$ is the least common multiple of $q/\gcd(q,1458)$ over its interior rival periods. For the upper gap the divisors are $q/\gcd(q,4374)$. The exact scan and least common multiples give:

| Target half-count | Interior rival periods | Least admissible lag |
|---:|---|---:|
| $416$ | $729,1458,1465,2187,2194,2201,2909,2923,2930,2937,3638$ | $234277726573367233276420890$ |
| $1042$ | $1097,1458,1819,1833,2194,2555,2569,2930,3277,3291,3305,3638$ | $1057890094869078924874875090$ |

All factors in both least common multiples are odd, so the lags are admissible. At a smaller lag in either row an actual rival splits that gap. Every other even target count has a strictly smaller gap already among the unavoidable rivals. This proves both the supremum and the smallest lag at which budgets can approach it. At either midpoint, feasible budgets begin at $361/292416480$, the distance to its target fraction, and end just below $1/401120$.

For spectral realization keep the guarded deficit $13/14$. Evaluating the same prime-free formula at times $0.006,0.007$ gives intervals $[2595825457205,2595825457232]/10^{13}$ and $[2904096120092,2904096120122]/10^{13}$, which straddle the lower midpoint. Times $0.027,0.028$ give $[7062418085274,7062418085346]/10^{13}$ and $[7210979761367,7210979761440]/10^{13}$, which straddle the upper one. Divide either crossing time by its lag to define the step. For lower recovery witnesses use the first single-reading pair with the long run shortened to width $412$ or $1038$, respectively. The words have even weight and antipodal count $416$ or $1042$, and in each pair the lag-eight counts are $10,11$. The moved-singleton collision and equal-parity upper bound give the same sharp record length for either design.

### The exact trade-off under a lag limit

Suppose the largest allowed displacement is $L$ ticks and the period cap is still $3644$. The table gives the supremum of usable inclusive errors for each $L$. Use the last row with $r\le L$. There is no feasible single-lag calibration if $L<1458$. At an indicated supremum an actual rival reaches an endpoint, so the error budget must stay strictly below that value. The table concerns the displacement between compared sites. Recovering the uniform-phase fraction from damaged data is a separate problem.

| First lag $r$ | New supremum | Target half-count |
|---:|---:|---:|
| $1458$ | $9/10630274$ | $1456$ |
| $4374$ | $9/10629548$ | $4$ |
| $103518$ | $8/8359415$ | $1408$ |
| $129762$ | $2/2055539$ | $1436$ |
| $313470$ | $8/8099831$ | $1396$ |
| $392202$ | $2/2008115$ | $1424$ |
| $610902$ | $1/999514$ | $1372$ |
| $2127222$ | $8/7974527$ | $1456$ |
| $9420138$ | $7/6299012$ | $1412$ |
| $23399442$ | $7/5318780$ | $1456$ |
| $6909422634$ | $13/8187346$ | $1424$ |
| $1394285249826$ | $13/8067850$ | $1228$ |
| $6889690844946$ | $13/8027506$ | $1060$ |
| $12443870163834$ | $11/6530329$ | $1424$ |
| $13212845916930$ | $1/531440$ | $1456$ |
| $455448411765378$ | $3/1390372$ | $1424$ |
| $89032424835061422$ | $3/1361872$ | $1268$ |
| $614872823747016870$ | $3/1356124$ | $1228$ |
| $820262589589445778$ | $5/2217956$ | $1424$ |
| $138624377640616336482$ | $1/413792$ | $1424$ |
| $42405520721965909868646$ | $1/406832$ | $1268$ |
| $461353221732332938949010$ | $1/405416$ | $1228$ |
| $11281114114122224674075410$ | $1/402560$ | $1060$ |
| $234277726573367233276420890$ | $1/401120$ | $416$ |

For a proof covering all $L$, write $r=1458k$ with $k$ positive and odd. At each even target half-count $c$ take $x=2c/2916$. Discard $x$ if it equals an unavoidable rival, and bound it between its adjacent unavoidable rivals $a_0,b_0$. These are the fractions from periods divisible by four other than $2916$, together with $0,1$. All other periods $q$ have odd shift order. Put $g_0=\gcd(q,1458)$. As $k$ varies, the positive rivals of period $q$ are among $2j/q$ with $1\le j\le(q-g_0)/2$, since $\gcd(q,r)$ is a multiple of $g_0$. Include those in $(a_0,b_0)$ as possible endpoints, keeping the period and count of every interior rival even when its fraction duplicates another period's fraction. For each $x$ the replay takes all pairs $a<x<b$ from these endpoints and $a_0,b_0$.

An interior rival $2j/q$ is absent exactly when $\gcd(q,r)>q-2j$, by the primitive lag capacity formula. Factor out $g_0$ to rewrite this as
$$
\gcd(q/g_0,k)>\left\lfloor\frac{q-2j}{g_0}\right\rfloor.
$$
Thus $k$ must be a multiple of at least one divisor of $q/g_0$ above that threshold. The divisor $q/g_0$ is always an option, because $j>0$. Every option is odd. To impose a new rival's condition, take all least common multiples of one previous requirement and one new option. Remove any resulting requirement divisible by a smaller one, since its multiples were already covered. Starting from the requirement $1$ gives exactly the union of the allowed sets of multiples. In particular the smallest remaining number gives the first lag $1458k$ at which $(a,b)$ has no rival in its interior. An interior rival equal to $x$ is treated by the same rule.

This search computes the exact upper envelope. At any allowed lag, the actual adjacent rivals for a feasible $x$ are among the listed endpoints, and their gap is included as soon as that lag is allowed. Conversely an interval from the search is free of rivals at its first lag, so the actual gap containing $x$ at that lag has at least its width. This converse also covers an endpoint that is absent at the first lag. The replay checks $5186$ endpoint pairs, compares half-widths by integer cross multiplication, and verifies the two actual neighboring rivals at each strict increase by constructing primitive words. All gaps used at strict increases have width at most $2/401120<1/1458$, so the neighboring odd counts of period $2916$ do not enter them.

The guarded edge of deficit $13/14$ realizes every tabulated midpoint. At $t=3/50$, the prime-free expression for $B(t)/(MD)$ lies in $(1.05123,1.05126)$ by rational interval substitution. Use the bounds for $\gamma_{\mathrm E},\pi$, logarithms and the exponential given in the seven-reading calculation. Every midpoint is in $(0,1)$ and $B(0)=0$, so continuity gives a positive crossing time. Dividing it by the row's lag gives the clock step. The replay checks that the distance from $x$ to its midpoint is strictly smaller than the half-width.

In particular, an inclusive tolerance of $10^{-6}$ first becomes feasible at lag $610902$. At that row the rival fractions are $1707/1814$ and $1037/1102$, the midpoint is $470279/499757$, and the target fraction is $686/729$. The rational step $h=76276432545/10^{18}$ gives a spectral reading between $9410153334433/10^{13}$ and $9410153334530/10^{13}$. Use the constants and rounding in the fixed-lag optimum calculation, with $t=610902h$. Enlarging this enclosure by $10^{-6}$ on both sides stays strictly inside the rival gap. The target lies within $10^{-6}$ of both enclosure endpoints, so this rational step suffices at the stated inclusive budget. The first increase, at lag $4374$, improves the supremum by only about $0.00683\%$.

Once calibrated at lag $610902$, the sharp recovery length is again $8747$ ticks for one unlocated deletion and at most one wrong label. Shorten the long run in the earlier single-reading pair to width $1368$. Its four isolated marks still have projections outside the run, both weights and antipodal counts are $1372$, and their lag-eight counts are $10$ and $11$. These are the two witnesses for the moved-singleton collision at $8746$ ticks. The equal-parity upper bound applies because $610902\equiv1458\pmod{2916}$.

### Recovering the calibration reading from a finite record

For every $r\equiv1458\pmod{2916}$, the exact worst-case duration needed to determine its uniform-phase mismatch fraction from an uncalibrated record is $14576$ original ticks. The hypotheses are least period at most $3644$, one deletion of unknown address and at most one wrong retained label. This duration applies to inference from the periodic model. Directly pairing observed labels at displacement $r$ requires observing across that displacement.

The [four-row recovery theorem](exact-mixed.md) identifies the word up to rotation in $4\cdot3644=14576$ ticks. For any compatible word of least period $q$, reduce $r$ modulo $q$ and count over one cycle. The fraction is independent of rotation. For sharpness use the all-zero word and the word with one mark at residue $3643$ modulo $3644$. At duration $4\cdot3644-1$, delete the first mark address $3643$ in both words. The second word has two surviving marks and the first has none. A record carrying just one of these two marks fits either word with one wrong label. The two fractions are $0$ and $2/3644$ because $r\equiv2\pmod 4$ and $3644$ is divisible by four, so $r$ does not fix the singleton. The same ambiguity at shorter durations follows by keeping the retained prefix and capping each deletion address at the final original tick. This sharp bound concerns computing the fraction for any record before calibration. The $8747$-tick bound concerns recovering the full profile when the calibration has already been verified.

The replay also implements a decoder at the $4B$ bound for period cap $B$. For a trial period $q\le B$ and deletion address $d$, put each retained label of index $j$ in residue $j+\mathbf{1}_{j\ge d}$ modulo $q$. The minimum number of wrong labels for this alignment is the sum of the minority counts over the residue classes. At least three labels survive in each class, so an alignment costing at most one error has a unique compatible label in each class, given by its majority. To try the next deletion address, only label $d$ changes residue, from $d+1$ to $d$ modulo $q$. Updating those counts and their contributions avoids scanning the record again. The first trial period with an alignment of cost at most one is the least period, since a proper period of its recovered word would already have passed the same test. The four-row theorem makes the recovered cycle unique up to rotation. Counting mismatches on that cycle computes the fraction at any requested lag. This takes $O(BN)$ time and $O(B)$ auxiliary space for a record of original duration $N\ge4B$. The replay exercises the lag-$610902$ calibration with one deletion and one flip, including deletions at both endpoints, and checks an incompatible record.

## An exact return on an autonomous integer clock

The assumed period cap can be replaced by a measured exact return for the same history. Write $p=2916$ and $r=610902$. For a periodic binary history of any finite least period, suppose its mismatch fraction at lag $p$ is zero and its fraction at lag $r$ is exactly $686/729$. The least period $q$ then divides $p$, because every phase agrees with its translate by $p$. The reduced denominator of $686/729$ requires $729\mid q$. Thus $q$ belongs to $\{729,1458,2916\}$. The first two periods give zero mismatch at $r$, which is a multiple of $1458$. Hence $q=p$. Alternatively, the exact return supplies period cap $p$ when only the earlier inclusive spectral budget $10^{-6}$ is available. That calibrated reading forces $q=p$ and even weight by the previous rival test.

Any positive tolerance for the return has a different consequence. Repeat a primitive $p$-word of half-count $1372$ at the antipodal lag $r$ a number $n\ge3$ of times, giving length $Q=np$. There are both like and unlike comparisons at this lag. Flip one bit from a like comparison and one from an unlike comparison, using different residues modulo $p$. The two edited sites are not partners at lag $r$, since the match type is the same at both ends of a lag edge. Each edit changes the half-count at $r$ by $+1$ or $-1$ respectively. Hence the new fraction at $r$ remains $686/729$. Only two residue classes modulo $p$ now have nonconstant bits, each with a single exceptional site, so the half-count at $p$ is two and the fraction is $4/Q$.

This new word has least period $Q$. Any shift outside multiples of $p$ differs from the original repeated word at at least $2n$ binary positions, of which at most four can be removed by the two edits. A shift by a multiple of $p$ would have to fix both exceptional sites separately, because their residues modulo $p$ differ. Such a shift is zero modulo $Q$. In fact $4/Q$ is the least positive lag-$p$ mismatch possible at a period $Q=np$ with exact lag-$r$ fraction $686/729$. If the half-count at $p$ were one, just one residue class modulo $p$ would vary. Its antipodal partner class would be constant. In computing the lag-$r$ mismatch, all other paired classes contribute multiples of $2n$ mismatches. The exceptional pair contributes $2u$ or $2(n-u)$, where $u$ is its number of ones, $0<u<n$. This contradicts the required total $2n\cdot1372$. Thus both arbitrarily long primitive histories and the sharp positive return defect occur on the same reversible edge.

### Three static integer rules supply the exact return

The [fixed native alphabet](https://github.com/the-omega-institute/trureturing-books/blob/d65ab24566f38b16d8b622e9bef8da40fbc7b9a4/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#ou-integer-guard-main) has 64 operators $M(X)=aX\bar b$, with $a,b$ scalar-positive Hurwitz half-units. If only their integer tests govern a static first-enabled list, the first enabled operator repeats, since the norm parity determining the enabled set is invariant. Each original letter has cube $I$: each of its two unit factors cubes to $-1$. Thus the state period is at most three. Longer exact returns require control data specifying which action fires at each stage.

Use the existing [scalar-tag FRACTRAN extension](https://github.com/the-omega-institute/trureturing-books/blob/d65ab24566f38b16d8b622e9bef8da40fbc7b9a4/books/omega-unification/en/appendix-a-native-quotient-sections.md#ou-native-64-state-parity-guard), with one tick per integral rule application. On the imaginary launch $v_0=(0,1,2,-3)$ set $v_1=(0,-2,3,1)$. These are primitive integer quaternions with squared norm 14 and dot product 1. The rotor $a=(1+i-j+k)/2$ gives $F(X)=aX\bar a$ and $F(v_0)=v_1$. Its conjugate in both factors gives $F^{-1}(v_1)=v_0$. The two signed permutations are original native letters and have strictly acute cosine $1/14$, hence deficit $13/14$. A scalar-only rule keeps the normalized direction fixed and represents a holding tick with no arc traversal. For a binary label use the direction of the current integer state.

Take the ordered three-rule list
$$
X\longmapsto\frac{X}{2},\qquad
X\longmapsto\frac{5\,2^{1371}}{3}F(X),\qquad
X\longmapsto\frac{3\,2^{1543}}{5}F^{-1}(X).
$$
At each step fire the first rule whose output has integer coordinates. Start at $X_0=3\,2^{1543}v_0$. Since the payloads are primitive and both maps are signed permutations, a rule's integer test is exactly divisibility of the positive common scale by its reduced denominator. The first rule applies $1543$ times. At $3v_0$ it fails, and the second rule gives $5\,2^{1371}v_1$. The first rule next fires $1371$ times, and at $5v_1$ only the third rule is enabled. It returns to $X_0$. All $2916$ pre-step integer states are distinct. The normalized binary period is $0^{1544}1^{1372}$, with exactly two crossings of the acute edge. Every visited state's squared norm is even and the largest coordinate magnitude is $9\cdot 2^{1543}$, requiring $1547$ bits. The rules use only the integer output test on the actual coordinate scale.

Two control primes also suffice with three rules. In order use
$$
X\longmapsto X/6,\qquad
X\longmapsto(2^{2915}/3)F(X),\qquad
X\longmapsto(3^{2915}/2)F^{-1}(X).
$$
Start at $2^{1543}3^{2915}v_0$. The common-scale exponents of $2,3$ after the $1543$ first-rule steps are $(0,1372)$. The second rule changes them to $(2915,1371)$ and applies $F$. After $1371$ further first-rule steps they are $(1544,0)$. The third rule returns them to $(1543,2915)$ and applies $F^{-1}$. The same primitive binary word is produced, with the same exact return at tick $2916$. Here the largest coordinate magnitude is $3\cdot2^{1543}3^{2915}$, requiring $6165$ bits.

Use the previously certified rational clock step $76276432545/10^{18}$ for the lag-$610902$ reading. The output word has half-count $1372$ at that lag and zero mismatch at lag $2916$. The original full RH kernel thus supplies the earlier $10^{-6}$ spectral calibration, and the integer rule execution supplies exact native return of the *same* normalized history. This execution makes its return independent of an assumed period bound. It uses prescribed scalar control rules and initial state, with holding ticks distinguished from the two strict arc traversals. The exact return does not come from equality with the full spectral reference at positive time. In the [frozen strict Gram theorem](https://github.com/the-omega-institute/trureturing/blob/b382e06148a5c89fafbe93fe9383e335bf6d66e9/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelGlobalStrictPositivity.lean#L207), applying the two-node Gram inequality to $(1,-1)$ gives $2(M-K(t))>0$ for $t>0$. The raw spectral deficit at the return time is therefore strictly positive.

The replay uses exact factored integer scales, checks the rotor actions in doubled coordinates, tests the actual first-enabled rule at each tick of both lists, verifies all 2916 distinct states and the return, and checks both binary counts. It also checks the nearby primitive competitors at lengths $3p,4p,5p,6p$. The control data are part of the state in these two constructions. The unextended fixed alphabet's period obstruction continues to apply if such scalar rules are unavailable.

### Preserving the reading at each literal chiral half-step

There is also an autonomous microscopic clock in which the two original factors of each crossing are executed separately. It has least normalized period $5832=2p$, and with half the preceding rational time step it has exactly the same deficit $637/729=(13/14)(686/729)$ at lag $2r$. The full integer state returns after $5832$ ticks. Both the phase class of coarse endpoints and the phase class of intervening states have this same mean deficit.

Use the coarse word of length $p=2916$, with ones at the integer interval $[40,1407)$ and at $1458+j$ for $j\in\{20,27,39,1420,1430\}$. There are $1372$ ones and none have an antipodal partner, so the coarse deficit is the same as above. At even microscopic tick $2i$ take $v_{w_i}$, the endpoint selected by coarse bit $w_i$. At odd tick $2i+1$, keep that endpoint if $w_i=w_{i+1}$. Otherwise execute the first factor of the transition. For a going crossing use left multiplication by $a$, followed at the next tick by right multiplication by $\bar a$. For a returning crossing use left multiplication by $\bar a$, followed by right multiplication by $a$. The two intervening vectors are $(2,1,3,0)$ and $(-2,1,3,0)$ respectively. Their squared norms are 14, their overlap with either endpoint has cosine $1/2$, and their mutual cosine is $3/7$. All chiral traversals have acute cosine $1/2$ and preserve integer coordinates.

The coarse transition indices are $39,1406,1477,1478,1484,1485,1496,1497,2877,2878,2887,2888$. There is exactly one antipodal pair in this transition set, namely $39,1497$. Their starting bits differ, and the two odd-tick midpoints have deficit $4/7$ in place of the original $13/14$. For each of the ten unpaired transitions, exactly one of the two antipodal sites changes to a midpoint. Five such pairs had matching bits and five had differing bits. The changes in the sum over these unordered pairs are $+1/2$ and $-3/7$, respectively, contributing $5/2-15/7=5/14$. The paired transitions contribute $4/7-13/14=-5/14$. Hence the total change is zero. The even-phase and odd-phase normalized deficits at lag $2r$ are exactly $637/729$. Dividing the earlier temporal step by two leaves the sampled spectral time unchanged.

Six runs of ones are necessary for this cancellation in the class with disjoint antipodal supports and a literal two-factor split at each crossing. For a word with $s$ one-runs and $m$ antipodal pairs of transitions, each such pair joins an upward transition to a downward transition. Conversely every upward transition whose starting zero has an antipodal one must be paired, because its next bit is one and then its antipodal bit must be zero. The unpaired transitions therefore give $s-m$ matching and $s-m$ differing pairs. For the paired transitions the midpoints either differ with cosine $3/7$ or coincide if opposite choices of which factor to apply first are used for the two directions. If $b$ midpoint pairs coincide, the change summed over unordered pairs is $(s-6m-8b)/14$. Equality requires $s=6m+8b$, with $m\ge1$ for a nonconstant word. The construction attains $s=6$ with $m=1,b=0$.

To make this prescribed microscopic path autonomous, list the twelve successive maximal coarse runs cyclically. Let their lengths be $l_i$ and starting payloads $u_i$, with indices $i$ modulo twelve. Choose distinct odd primes $P_i,R_i$, for example the first 24 odd primes in alternating order. Use a shared first-priority scalar holding rule $X\mapsto X/2$. For run $i$, write $a_i=a$ or $\bar a$ according to its outgoing direction. Add the two rules
$$
X\longmapsto\frac{R_i}{P_i}a_iX,\qquad
X\longmapsto\frac{P_{i+1}2^{2(l_{i+1}-1)}}{R_i}X\bar a_i .
$$
Start at $2^{2(l_0-1)}P_0u_0$. The scalar holding rule fires $2(l_0-1)$ times. The following left rule is uniquely enabled, leaves no factor of two in the scale, and changes the tag to $R_0$ at its chiral midpoint. The right rule for that tag then executes and sets the initial scale for the next run. The chiral half-unit actions preserve the even-sum lattice and squared norm $14$. Each resulting payload is primitive because $14$ is squarefree, so an odd denominator must divide the scalar tag even for an attempted rule that fails. The $24$ chiral rules may be listed in any order after the holding rule. The sum of the run lengths is $p$, and each run has $2l_i$ microscopic steps. The distinct tags and strictly decreasing countdowns make all $2p$ pre-step integer states distinct and the last state returns to the initial one.

The normalized microscopic history is primitive as well. A translation preserving it must take each midpoint to a midpoint, hence has even length since midpoints appear only at odd ticks. Its action on even ticks would preserve the primitive coarse word, which has a uniquely longest run of ones. Thus such a translation is a multiple of $2p$. This construction realizes the bridge with literal left and right primitive factors and scalar-only holding ticks. Its integer return is proved from the static guards.

## The minimum number of native traversals does not select a history

Allow every binary coarse word of period $p=2916$ on the two signed endpoints $v_0,v_1$. At lag $p/2$ require half-count $C=1372$. Split each crossing into its literal two factors, allowing either order, and keep both microscopic phases at exact signed Gram deficit $637/729$ at this displacement. The least possible number of coarse crossings is **ten**, giving **twenty** chiral traversals. With the same order of factors at all crossings the minimum is twelve coarse crossings. In either model every traversal has angle $\arccos(1/2)=\pi/3$, so these are also length minima on this edge. Two inequivalent words attain the ten-crossing bound, even with the one-tick coarse mismatch fixed. These minima allow both endpoints to be occupied at an antipodal pair. The original bilateral alphabet has just one letter carrying $v_0$ to $v_1$ and just one carrying $v_1$ to $v_0$, as the replay checks by enumerating all $64$ pairs of factors on each endpoint. Each crossing therefore has just the two possible orders of this factorization.

### Counting the odd-phase correction

Regard the $p/2$ unordered pairs $\{i,i+p/2\}$ as a cyclic sequence. Each is at first equal or unequal, according to the bits at its two sites. A crossing at a site means its bit changes on passing to the next coarse tick. Let $f$ count pairs with exactly one crossing whose initial bits are equal. The same number of one-crossing pairs have initially unequal bits: these are the opposite changes of the cyclic equal/unequal indicator. Let $m$ count two-crossing pairs with opposite initial bits, and $n$ count two-crossing pairs with equal initial bits. Thus the number of one-runs in the coarse word is $s=f+m+n$. Both equal and unequal pairs occur since $0<C<p/2$. Hence $f\ge1$.

Measure changes in the sum of deficits over the unordered pairs in units of $1/14$. For one crossing the two possibilities contribute $+7$ and $-6$, so their combined contribution is $f$. For the two-crossing pairs counted by $m$, different midpoints contribute $-5$, and equal midpoints contribute $-13$. Let $b$ of these pairs have equal midpoints. For the pairs counted by $n$, equal midpoints contribute zero, and different midpoints contribute $+8$. Let $a$ of these pairs have different midpoints. Indeed, the original deficits of matching and differing bits were $0$ and $13/14$, each endpoint-to-midpoint deficit is $1/2$, and different midpoints give deficit $4/7$. Exact phase agreement is therefore equivalent to
$$
f-5m+8(a-b)=0,
\qquad 0\le a\le n,\quad 0\le b\le m.
$$
If a uniform order of factors is used, then $a=b=0$, giving $f=5m$ and $s\ge6$. With either order, if $a\le b$, then $f\ge5m$ and $m\ge1$, since $f>0$. If $a>b$, then $n\ge a-b\ge1$ and $5m\ge f+8(a-b)\ge9$, hence $m\ge2$. The only way this could give $s\le4$ is $f=1,m=2,n=1,a-b=1$. In that case the proposed correction is $-1$. Hence $s\ge5$. With the earlier $10^{-6}$ tolerance on each phase's normalized reading, the difference of the two deficits is at most $2(13/14)10^{-6}<2/(14p)$. The correction still must vanish, and the spectral enclosure selects the unique even-phase half-count $1372$.

There is the same lower bound even if the spectral tolerance applies only to the uniform mean over all $2p$ ticks and the coarse half-count is unspecified. For $K=f-5m+8(a-b)$ the uniform mean in units of $13/14$ is $(26C+K)/(13p)$, since the odd-phase change divided by two is $K/(14p)$. The spectral enclosure lies less than $2.5\cdot10^{-7}$ away from $686/729$, so the $10^{-6}$ budget pins the uniform mean to $686/729$ on this grid. Thus $K=26(1372-C)$. If the match indicator is constant, then $C=0$ or $C=p/2$, and neither is possible for $s\le5$ since $|K|\le13s$. Otherwise $f\ge1$. For $s\le4$ we have $14-13s\le K\le8s-7$, leaving only $0$ or $-26$ as possible multiples of 26. Zero was excluded above. To reach $-26$ one needs $m\ge3$ because $K\ge f-13m$. With $s\le4$ this forces $(f,m,n)=(1,3,0)$, for which $K=-14-8b\ne-26$. For a uniform order and $s\le5$ the bounds instead give $-19\le K\le5$, so $K=0$ and the six-run lower bound still applies.

### Two different shortest clocks

Let $H=p/2=1458$. Define a period by writing its first-half and second-half bits as the two entries of a pair at each of $H$ consecutive positions. Use the following seven constant pair blocks in order:

| Pair | $00$ | $11$ | $10$ | $01$ | $00$ | $10$ | $01$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| First word | 20 | 20 | 500 | 200 | 46 | 300 | 372 |
| Second word | 20 | 20 | 500 | 1 | 46 | 300 | 571 |

In each row the unequal pair blocks have total length $1372$ and the equal ones have total length $86$. When comparing the last position to the next one, swap the two coordinates of the initial pair, since the first half now enters the second. In both rows the changes of the pair sequence give $f=2,m=2,n=1$. Use the left factor first except at the transition of the second half's bit from the first $00$ block to $11$, namely at absolute index $H+19$. There the right factor comes first. That pair now has different midpoints and the two opposite-bit transition pairs still have different midpoints, so $a=1,b=0$. The correction vanishes exactly.

Both coarse words have five runs of ones and a uniquely longest zero run, so their coarse least periods are $2916$. Their chiral refinements have least period $5832$ by the odd-only midpoints. Each can be executed by the preceding prime-tag scheme, with twenty chiral rules and the common scalar hold for a total of twenty-one rules. At the one right-first crossing use right multiplication first and left multiplication second. They commute as operators on the quaternion, so the signed endpoint is unchanged. Distinct tags and the decreasing exponent give the raw integer return. The two words each have coarse half-count five at lag one. At lag two the half-count is ten for the first and nine for the second, as both have all runs of length at least two except for the single one-site run in the second word. Thus even the exact return, optimal chiral length and the two calibrated phase averages leave different normalized histories.

### A uniform reading can lose parity at the same minimum length

The uniform-phase constraint alone also admits an odd-weight coarse word at the ten-crossing minimum. Take the coarse half-pairs from seven blocks as follows:

| Pair | $00$ | $11$ | $00$ | $11$ | $10$ | $00$ | $10$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Width | 20 | 20 | 20 | 20 | 500 | 7 | 871 |

Here $C=1371$, the weight is $1451$, and the transitions give $f=2,m=0,n=3$. Apply the right factor first at indices $H+19,H+39,H+59$ and the left factor first everywhere else. This makes $a=3,b=0$, hence $K=26$. Consequently the mean has $26C+K=26\cdot1372$, exactly the same target. The even and odd phases separately have deficits $5941/6804$ and $17849/20412$, respectively. Their difference is nonzero. All ten crossings and the holding ticks use the same twenty-one-rule prime-tag construction. The coarse word has a uniquely longest zero run, and the complete microscopic word is primitive by the earlier argument. The replay verifies both phase deficits through their sum, all $5832$ distinct raw states, and the exact return. Thus for the refined clock, parity identification by the original rational fraction requires observing the registered coarse phase or resolving the two phase averages. The uniform mean and minimum native angular cost admit both parities.

### All two-point reads can lose the direction of time

The second five-run clock above and its time reversal have identical distributions of signed Gram deficits at **every lag, separately on both microscopic phases**. They are two legal shortest clocks with exact integer returns. An ordered three-point observation on the same signed histories distinguishes them.

Write $x_i=v_{w_i}$ and let $y_i$ be the odd-tick state between $x_i$ and $x_{i+1}$, using normalized signed directions. Let $A(k)$ be the mean coarse endpoint deficit at lag $k$, and let $c$ count coarse crossings per period $p$. A hold has $y_i=x_i=x_{i+1}$. At a crossing the midpoint has dot product $1/2$ with either endpoint. The vector $(x_i+x_{i+1})/2$ has dot product $(1+1/14)/2=15/28$ with either endpoint. Thus the deficit to a coarse endpoint increases by $1/28$ relative to this linear interpolation whenever the odd tick is a crossing. For an odd microscopic lag this gives, for either starting phase,
$$
D_0(2k+1)=D_1(2k+1)=\frac{A(k)+A(k+1)}2+\frac{c}{28p}.
$$
For the odd starting phase, shift the comparison to read the crossing at the initial site; its two endpoint lags are $k+1$ and $k$. This identity is independent of the order chosen at each crossing.

Under reversal with tick map $t\mapsto-t$ modulo $2p$, the deficit in phase $e$ at lag $j$ becomes the original deficit in phase $e+j$ modulo two. This follows by shifting the start and exchanging the two arguments of the dot product. For even $j$ the phase stays the same. For odd $j$ the two phase means coincide by the formula. Each phase has exactly $c$ pairs at deficit $1/2$, one for each midpoint, and all other pairs have deficit $0$ or $13/14$. The mean and the midpoint count fix those two remaining counts. Reversal therefore preserves the entire distribution at each lag and phase.

The reverse crossing uses the inverses of the two original factors in reverse order; the original alphabet contains both inverse factors. Reversing the coarse word and applying the prime-tag construction gives a static first-enabled table for that direction as well. It uses the same number of traversals and has all $5832$ raw states distinct before the exact return. Each normalized history is primitive.

For the separation, count odd ticks $t$ at which the state is a crossing midpoint and the even-tick states at $t+3$ and $t+695$ are different. This event uses two entries of the ordered three-point Gram matrix. The deficits from $t$ to $t+3$ and from $t+3$ to $t+695$ must be $1/2$ and $13/14$, respectively. With $t=2i+1$, this is exactly the coarse test
$$
w_i\ne w_{i+1},\qquad w_{i+2}\ne w_{i+348}.
$$
Using the second row of the seven-block table above, the forward successful indices are $586,1477,1997,1998,2915$. For the reversed word $w_{-i}$ they are $1418,2329,2896$. The event probabilities are therefore $5/2916$ and $3/2916$ under uniform odd phase. This event is invariant under cyclic relabelling of the launch while distinguishing the two orientations. The replay executes both rule tables, verifies the histograms for both phases at all $5832$ lag residues, and evaluates the ordered test on the emitted states.

### Reconstructing the signed clock from ordered Gram laws

The complete ordered three-point Gram laws determine the normalized microscopic history for every clock meeting the finite spectral conditions below. The ambiguity consists of a cyclic change of phase origin and independent global exchanges of the endpoint and midpoint labels. The comparison is against all binary histories of the known coarse period on the fixed two-endpoint edge, with the original two-factor splits and scalar-only holds. The argument uses exact integer observation counts. Its first step uses the frequency-marching idea of Bendory, Boumal, Ma, Zhao and Singer, with the observed crossing indicator in the third factor. A second inversion recovers the midpoint labels. [Bispectrum Inversion with Application to Multireference Alignment](https://arxiv.org/abs/1705.00641)

Write $s_i=(-1)^{w_i}$ and $c_i=1_{w_i\ne w_{i+1}}$, with indices in $\mathbb Z/p\mathbb Z$. From an odd start at tick $2i+1$, read the states at offsets $2a-1,2b-1$ for $a,b\in\mathbb Z/p\mathbb Z$, interpreting offsets modulo $2p$. These states are coarse endpoints. The start is a midpoint precisely when its deficit to either endpoint is $1/2$. The two endpoint deficits identify equality of their bits. The observed counts therefore give
$$
F(a,b)=\sum_i c_i s_{i+a}s_{i+b}.
$$
Use the field $\mathbb F_{58321}$ with primitive $p=2916$-th root $r=69$. Trial division through $241$ proves primality, and $r^p=1$ with $r^{p/2},r^{p/3}\ne1$ verifies the order. Write $S_k=\sum_i s_i r^{ki}$ and $C_k=\sum_i c_i r^{ki}$. Summing in both lag variables gives
$$
B(k,l)=\sum_{a,b}F(a,b)r^{ka+lb}=S_kS_lC_{-k-l}.
$$
Translation by $i$ in the two lag sums contributes $r^{-ki}$ and $r^{-li}$. Frequency indices are modulo $p$. Both transforms have an inverse with normalization $1/p$.

The conditions are that $C_k\ne0$ for every $k$, and that the set $I=\{k:S_k\ne0\}$ contains $1,2,3$ and has no two consecutive excluded residues on the circle. These conditions hold for both five-run words in the table, the second word's reversal, and the odd-weight five-run word. They also hold for the two delayed-separation words with the same pair labels as the first table but widths $(42,43,1,x,1,1,1370-x)$, where $x=684,685$, and right first only at $p/2+41$. For the five forward words in the order just specified (first table rows, odd-weight word, and the two delayed-separation words), the excluded sets are $\{729,1458,2187\}$, $\{1458\}$, $\varnothing$, $\{0,1458\}$ and $\{0,972,1944\}$. To check the listed sets by sums over crossings use
$$(1-r^k)S_k=\sum_i(s_i-s_{i-1})r^{ki}$$
at nonzero $k$ and the sign sum at zero. Both transforms retain the required conditions under reversal for the second word. The reconstruction replay checks the known clocks against the stated conditions.

If a rival has the same data, the nonzero $B(k,1)$ forces $S'_k\ne0$ for every $k\in I$. For any $k\notin I$, $k+1,k-1\in I$. The nonzero $B(k-1,2)$ therefore forces $C'_{-k-1}\ne0$. Now $B(k,1)=0$ forces $S'_k=0$. This gives equality of supports without any symmetry assumption on roots. Put $U_i=S_{i+1}/S_1$, and let $J=I-1$ be its support. For $i,j,i+j\in J$,
$$
\frac{B(i+1,j+1)}{B(i+j+1,1)}=\frac{U_iU_j}{U_{i+j}}.
$$
If two spectra agree on the observations and $d_i=U'_i/U_i$, then $d_{i+j}=d_i d_j$ on these indices. The residues $0,1,2$ belong to $J$, so $d_0=1$ and $d_2=d_1^2$. Walk forwards through $J$ starting from zero in cyclic order. Each step is of length one or two. The corresponding relations propagate $d_1$ to the power of the unwrapped index. Returning to zero gives $d_1^p=1$. Hence $d_1=r^j$, and the inverse transform shows that the rival sign word is a cyclic translate times one common nonzero scalar. Because both words take values in $\{1,-1\}$, the scalar is $1$ or $-1$. This also gives the decoder: set the provisional first ratio to one, use the observed relation with $(i,j)=(1,1)$ to fix the provisional second ratio, and propagate until the wrap determines the first ratio's $p$-th power. Any root gives a translated answer. Normalize the first recovered sign to one. The decoder uses the $l=1,2,3$ slices of $B$ only.

Having recovered the coarse word, its switch indicator and hence $C$ are known, up to the chosen translation. Let $m_a(i)$ indicate that the two odd vertices at coarse offsets $i,i+a$ are both midpoints of different types. Their deficit is $4/7$, which occurs exactly in this case. The complete odd-phase triple law gives the joint count
$$
G_a(b)=\sum_i m_a(i)c_{i+b}.
$$
Indeed, conditional on that first pair of deficit $4/7$, the first-to-third deficit is either $0$ or $4/7$ exactly when the third odd vertex is a midpoint. Transforming the lag $b$ gives $\widehat G_a(k)=\widehat m_a(-k) C_k$. There are no zeros of $C_k$, so inverse transformation recovers every bit of $m_a$. This remains true at frequencies missing from $S$. Choose any reconstructed switch $i_0$ as the reference midpoint. For every other switch $j$, $m_{j-i_0}(i_0)$ says whether its midpoint agrees with that reference. Holds are already determined by the endpoint word. This reconstructs the two possible midpoint labels up to a single global exchange. The independent global exchanges preserve all Gram laws: the endpoint pair, midpoint pair and all mixed pairs have fixed deficits $13/14,4/7,1/2$. With either exchange every prescribed crossing remains executable by selecting one of its two orders. Thus the stated equivalence is exact.

The Rust replay computes the mixed observation counts from the six emitted integer histories, reconstructs the signs from the three spectral slices, recovers the midpoint labels by inverse transforms, and checks agreement with the emitted history under a common cyclic shift and the two global exchanges. The known coarse period and the endpoint–midpoint geometry are essential inputs. The recovered history carries no information about the magnitude of the scalar tags used in its execution.

### Recovering ten crossing midpoints with six pair readings

The midpoint step can use only six additional odd-phase pair readings after reconstructing the endpoint word. This holds when the unique-distance edges connect the crossing positions after the three antipodal pairs are contracted. The replay verifies this on nine actual shortest clocks, including witnesses with one or two zeros of the crossing spectrum and one with equal midpoint populations.

Use $p=2916$ and the two-factor split model of the preceding sections. For a shortest clock satisfying the $10^{-6}$ uniform calibration, $s=f+m+n=5$ and $K=26(1372-C)$. The cases $C=0,p/2$ are excluded by $|K|\le65$, so $f\ge1$. Substituting $1\le f\le5$, $0\le m\le5-f$, $n=5-f-m$, $0\le a\le n$ and $0\le b\le m$ into $K=f-5m+8(a-b)$ leaves only
$$
(f,m,n,a,b)=(2,2,1,1,0)\quad\text{or}\quad(2,0,3,3,0).
$$
Indeed the bounds $14-13s\le K\le8s-7$ permit $-26,0,26$ here. For $-26$ the congruence gives $f-5m\equiv6\pmod8$, whose only feasible $(f,m)$ is $(3,1)$, too small in magnitude even for $b=1$. For zero the only feasible $(f,m)$ is $(2,2)$ with $a-b=1$. For $26$ the congruence gives $f-5m\equiv2\pmod8$, leaving $(2,0)$ or $(1,3)$. In the latter $n=1$ and $K\le 1-15+8=-6$, so $m=0$ and $a=3$. Thus in either retained case $m+n=3$, $a=n$ and $b=0$. Each of the three antipodal crossing pairs has different midpoints. All assignments satisfying those three relations give the same calibration for the fixed coarse word, since the formula for $K$ has no other midpoint dependence.

Given the endpoint word, list the ten crossing positions. For a circular distance $0<d<p/2$ occurring in just one unordered pair of crossing positions, take the odd-phase count of pairs at microscopic lag $2d$ with deficit $4/7$. Only two different midpoint types have that deficit. The unique pair contributes exactly once when its midpoint types differ, so the count is its inequality bit. Join those two crossing positions by an edge. The free antipodal relations contract the ten positions to seven components, with the sign within each pair known up to its component choice. If the unique-distance edges connect those components, a spanning tree gives six reads. Propagating from one reference midpoint recovers all labels up to global exchange. There are $2^6$ possible calibrated assignments modulo that exchange before reading the edges, since the unpaired crossings and the three pairs may each be flipped independently. Binary queries of this unique-distance kind therefore require six in the worst case, even if chosen adaptively. This count concerns the midpoint step after the endpoint word has been determined.

The endpoint step also admits holes in the crossing spectrum. Keep $B(k,l)=S_kS_lC_{-k-l}$ over the same field, and suppose $C$ has $z$ zero modes. Require that $S$ be nonzero at $1$ through $z+3$, with no consecutive omitted modes, and that $C$ be nonzero at $-4$ through $-(z+4)$. The slices $l=1$ through $z+3$ suffice. For a supported $k$, at least one entry $B(k,l)$ with $1\le l\le z+1$ is nonzero, since the sums are distinct. When $S_k=0$, all these entries vanish. For a competing history, a nonzero entry forces the same supported coefficient. At an omitted $k$, use a nonzero $B(k-1,l+1)$, which exists by the same count and shares its crossing factor with the zero $B(k,l)$. This forces the competitor to omit $k$ too.

Write $d_k$ for the quotient of the competing and reference endpoint spectra on their common support. The identity for $B$ gives
$$
d_2d_l=d_1d_{l+1}\qquad(2\le l\le z+2)
$$
by comparing $B(2,l)$ with $B(l+1,1)$ at the identical frequency sum. Thus the initial quotients form a geometric progression with ratio $d_2/d_1$. At a step of length $e=1$ or $2$ between supported endpoint frequencies $k,k+e$, choose $1\le l\le z+1$ so that $B(k+e,l)\ne0$. Comparing it with $B(k,l+e)$ gives $d_{k+e}/d_k=d_{l+e}/d_l=(d_2/d_1)^e$. Traversal around the support and the inverse transform work as above. The only freedom in the endpoint sequence is a cyclic origin and a common sign.

In addition to the six clocks of the preceding reconstruction, the replay uses these three exact shortest witnesses. In the first row use the seven pair labels of the odd-weight example and in the other rows use the first table's labels. The right-first positions are specified by their offsets from $p/2$.

| Widths | Right-first offsets | Missing crossing modes |
|---|---|---|
| $(18,18,19,18,496,14,875)$ | $17,35,54$ | $1458$ |
| $(17,18,497,4,51,300,571)$ | $16$ | $729,2187$ |
| $(20,20,500,1,46,300,571)$ | $19,39$ | none |

The first has the same two phase values as the odd-weight example, while the other two have $637/729$ in each phase. In the first row five crossings are even and five odd, so the alternating mode vanishes already over the integers. The second row has crossing counts $(3,2,3,2)$ modulo four, so both primitive fourth-root modes vanish. In the last row each midpoint type appears five times. The replay executes all nine integer tables, checks the spectral conditions and uses six actual pair counts to recover the ten midpoint labels of each clock under the same cyclic shift as its endpoint word.

### Identical pair laws can hide different midpoint words

Fix the first table's half-pair labels and choose widths $(32,32,335,351,22,351,335)$. The crossing sites in increasing order are
$$
31,398,771,1122,1489,1521,1856,2207,2580,2915.
$$
Choose the midpoint labels $0101110000$ and $0000111010$ on this list. They are realized by right-first sites $1489,2207,2915$ and $398,1122,1489,1856,2207,2580,2915$, respectively. Both words have opposite midpoint labels at all three antipodal crossing pairs. They have the same coarse half-count $1372$, and both calibrate to $637/729$ in each phase with twenty traversals and an exact $5832$-tick integer return. The common primitive endpoint word fixes the alignment. The midpoint words are distinct even after permitting a global midpoint exchange.

For a pair of crossing sites with increasing indices $i,j$, its unordered circular distance is $min(j-i,p-j+i)$. Count it if its midpoint labels differ. Both words have precisely the following common multiset of counted distances:
$$
egin{aligned}
335,351,367,367,373,399,686,718,718,734,734,750,1059,1085,\
1091,1091,1107,1123,1394,1426,1426,1458,1458,1458.
end{aligned}
$$
This is obtained by listing the $4cdot6=24$ pairs with one member of each label. The common multiset determines the odd-to-odd counts of deficit $4/7$, with multiplicity two at the antipodal lag. At every even lag the crossing locations and held endpoints also fix the midpoint-pair total and all cases involving endpoints. At every odd lag midpoint labels have no effect, since the other state is an endpoint. Thus the two clocks have the same full phase-resolved two-point deficit histograms at every lag. They also have the same mixed three-point data $F$ used in the endpoint reconstruction. These data cannot determine the midpoint word uniformly, even with a known endpoint word and a nonvanishing crossing spectrum. The replay checks the histograms directly and distinguishes the clocks with an odd-phase ordered triple at offsets $(0,670,734)$. Require that the first and second states be different midpoints, and the third be a midpoint. The first word gives zero occurrences and the second gives one. In the second word the successful starting crossing is $2580$.

## Reproduction

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O calibration-replay.rs -o /tmp/waist-calibration
/tmp/waist-calibration
```
