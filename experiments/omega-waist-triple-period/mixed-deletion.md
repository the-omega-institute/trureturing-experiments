# Recovering a periodic clock after a deletion and a label error

On a fixed reversible edge let each compatible binary word have period at most $B$. The original duration $n$ is known. Exactly one label is deleted at an unknown address, and at most one retained label is flipped. For $B\ge2$, write $T$ for the least duration that always identifies every uniform-phase lag-mismatch fraction. Then
$$
4B\le T\le5B-1.
$$
In particular $14576\le T\le18219$ at $B=3644$. If two candidates have a common period $p\ge2$, the exact threshold for that class is $4p$. More generally, with at most $e$ retained flips and one unlocated deletion, the common-period threshold is $(2e+2)p$. At the upper bound, the compatible words are rotations of one another. Their deletion addresses may differ. For $B=1$ all lag-mismatch fractions are zero.

The two deletion-only survivor strings of any compatible pair have Hamming distance at most two. Conversely, any two deletion-only survivor strings at distance at most two give a shared corrupted record by distributing their differing bits, at most one per candidate. More generally the corresponding distance budget is $2e$.

**Common period.** At length $n=kp$, suppose $x,y$ have common period $p$ and are not shifts. Reverse both if necessary so that $x$ deletes at $a$ and $y$ at $b\ge a$, using zero-based indices. The mismatch indicators $A_i=\mathbf1_{x_i\ne y_i}$ and $D_i=\mathbf1_{x_{i+1}\ne y_i}$ each have at least one mark per period. If $b-a=sp+r$ with $0\le r<p$, the survivor comparisons use $A$ outside $[a,b]$ and $D$ on $[a,b)$. Removing $[a,b]$ removes at most $s+1$ periods' worth of marks of $A$, and the interval $[a,b)$ has at least $s$ periods' worth of marks of $D$. The Hamming distance is therefore at least $k-1$. Take $k=2e+2$. For sharpness compare the zero word with a word marked only at residue $p-1$. At $kp-1$ the latter has $k-1$ marks. Delete one mark from it and any tick from the zero word, then distribute the remaining $2e$ mismatches. The lag-one fractions are $2/p$ and zero. Truncating either candidate to a shorter duration and deleting at the old address or its last tick, whichever is earlier, produces the same prefixes of the corrupted record. This also proves the general lower bound at $p=B$ and $e=1$.

**Different least periods.** Suppose $x,y$ have least periods $p>q$ and two deletion-only survivor strings at Hamming distance at most two. Assume $n\ge5p-1$. Again orient the records with deletion addresses $a\le b$ in $x,y$, respectively. Let $\delta_i=y_i-x_i$ on the bi-infinite periodic extensions. On indices $0,\ldots,n$ define
$$
H_i=
\begin{cases}
x_a,&i\le a,\\
y_{i-1},&a<i\le b,\\
y_b,&b<i.
\end{cases}
$$
For $0\le i<n$ write $\delta_i=H_{i+1}-H_i+E_i$. The nonzero $E_i$ are exactly the disagreements of the survivor strings, each with value $1$ or $-1$. Their indices agree with the original positions off $[a,b]$. In the shifted interval, the comparison $y_i-x_{i+1}$ at survivor rank $i$ is placed at position $i+1$. If $a=b$ the middle interval is empty and the deleted position contributes no residual.

Let $F_t=\sum_{i=t}^{t+q-1}\delta_i$ and $G_t=\sum_{i=t}^{t+p-1}\delta_i$. Then $F$ has period $p$, and $G$ period $q$. Also $F$ is not identically zero, since $F_{t+1}-F_t=x_t-x_{t+q}$ and $x$ has least period $p>q$. For $0\le t\le n-q$, the telescoping difference $H_{t+q}-H_t$ can be nonzero only if the window crosses $a$ or $b$. More precisely its two contributions are
$$
\mathbf1_{t\le a<t+q}(y_{t-1}-x_a)
 +\mathbf1_{t\le b<t+q}(y_b-y_{t-1}).
$$
This uses the $q$-periodicity of $y$ and is valid also when a window crosses both addresses. Each contribution, including each of the at most two $E$ terms, occupies a strip of $q$ possible starts. A strip meets any residue modulo $p$ at most once.

Let $S\subset[0,p)$ be the set of nonzero residues of $F$. A residue in $S$ occurs at least four times among the window starts, because $n-q+1\ge4p+1$. With at most four strips, each such residue occurs exactly four times, at $t,t+p,t+2p,t+3p$, and each occurrence receives a nonzero contribution from a different strip. In particular there are two residual errors and both boundary strips contribute. The four contributions, which have values $\pm1$, must agree by $p$-periodicity. Each strip has fixed sign when nonzero, so by complementing both words we can take $F=1$ on $S$, $x_a=0$, $y_b=1$ and both residual errors positive. The four event coordinates, consisting of the two addresses and the two nonzero $E_i$ positions, occur in the same sorted order for every $t\in S$. One falls within each interval $[t+jp,t+jp+q)$ for $j=0,1,2,3$. The earliest event confines all $t\in S$ to an interval of length $q$, so $S$ injects modulo $q$. Also $t\ge1$, since otherwise the residue zero would have five starts in $[0,n-q]$.

For the $p$-window sums use $\widetilde H_i=x_i$ on $a<i\le b$, with the same constants $x_a$ and $y_b$ outside. Now each residual error inside the shifted interval is moved one tick left, and errors outside that interval keep their positions. All remain positive. Every $p$-step has $\widetilde H_{s+p}\ge\widetilde H_s$, by $p$-periodicity inside the middle interval and the outer constants $0,1$. Thus $G$ is nonnegative on the whole $q$-cycle. For each $t\in S$, the four consecutive $p$-windows starting at $t-1+jp$ lie in the record, since $1\le t\le p-1$ and $n\ge5p-1$. They contain both positive errors, and their endpoints lie on opposite sides of the deletion addresses. Their $G$ values sum to three.

Let $j_1<j_2$ be the positions of the two residual errors in the sorted event order, before moving any error one tick left. Each $G_{t-1+j_ip}$ is positive, as the shifted coordinate still lies within that $p$-window. Summing on entire periods gives
$$
\sum_{s=0}^{q-1}G_s
 =p\sum_{s=0}^{q-1} y_s-q\sum_{t=0}^{p-1}x_t
 =\sum_{t=0}^{p-1}F_t
 =|S|.
$$
Thus $G$ takes only values zero and one, and its support modulo $q$ equals both $S-1+j_1p$ and $S-1+j_2p$ there. It has period $(j_2-j_1)p$. If $j_2-j_1$ is one or two, the four terms starting at $t-1+jp$ cannot sum to three, since they are all equal or repeat in two pairs. Otherwise the two errors are the first and last events. Both then occur outside the shifted interval and keep their coordinates when using $\widetilde H$. In particular $G_t>0$ for each $t\in S$. Its support is now both $S$ and $S-1$ modulo $q$, so $G$ is constant one. Again the four terms cannot sum to three. This rules out different least periods at $n\ge5p-1$.

For the upper bound take $n=5B-1$. Equal least periods are covered by the common-period result. For greater durations, take a common prefix of the survivor lists at the claimed sufficient length. Complete the corresponding prefix of the original record by keeping the original deletion if it lies inside it, or deleting the last tick of that prefix otherwise. The error count cannot increase. A surviving word then identifies all lag fractions by uniform phase on any compatible cycle.

An exhaustive finite replay through $B=11$ also finds sharp thresholds $18$ and $22$ at $B=4$ and $B=5$, respectively, so $4B$ cannot be a general upper bound without further analysis. At $B=4$ and $n=17$, the phase-zero words $0010$ and $001$ yield survivor strings at Hamming distance two by deleting ticks $3$ and $11$. At $B=5$ and $n=21$, the phase-zero words $10110$ and $101$ yield distance two by deleting ticks $6$ and $14$. The general sharp value at $B=3644$ remains between the stated bounds.

### Any positive budget of retained flips

With one unlocated deletion and at most $e\ge1$ retained flips, the worst-case duration is between $(2e+2)B$ and $(2e+3)B-1$ for $B\ge2$. The common-period lower bound already proves the first inequality. For the second, set $m=2e+2$ in the same window-sum proof. Now there are at most $m$ strips. At $n\ge(m+1)p-1$, every nonzero residue of $F$ occurs exactly $m$ times, once in each strip. The $m$ events then consist of the two boundaries and $2e$ positive errors after a common complement if needed. The same injection into residues modulo $q$ and equality of sums show that $G$ has values zero and one, with support equal to $S-1+jp$ for every error position $j$ in the sorted event order. The $m$ windows starting at $t-1+jp$ are in the record and sum to $m-1$, from the boundary difference one and the $m-2$ errors. For $e\ge2$, at least four error positions are separated by just two boundaries, so two errors have adjacent positions $j,j+1$. The support identities give $G$ period $p$, making all $m$ terms equal and contradicting their sum $m-1$. For $e=1$ the preceding proof gives the same bound. For $e=0$ the separate parity-dependent theorem supplies the sharp value.

A decoder for a fixed trial period $p$ keeps the number of zeros and ones assigned to each residue. Start with deletion at zero. Moving the trial address from $a$ to $a+1$ moves one retained label from residue $a+1$ to $a$ modulo $p$. The minimum number of flips for this trial is the sum of the minority counts in all residues, and the move changes only the two affected terms. Trying all addresses and periods costs $O(Bn)$ operations with $O(B)$ working space, before computing the requested lags. Under the upper bound, the lag profile of any feasible majority word is the unique answer.

## Exact finite replay

The replay enumerates every binary cycle of least period at most $B$ for $2\le B\le11$. For each phase and deletion position it inserts the unchanged survivor record and every string obtained by changing one retained label. A shared record is ambiguous exactly when its two compatible cycles have different lag profiles. Different least periods already give different profiles because the zero lags are precisely multiples of the least period. The replay also checks the explicit singleton witness at $B=3644$.

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O mixed-deletion-replay.rs -o /tmp/waist-mixed-deletion
/tmp/waist-mixed-deletion
```
