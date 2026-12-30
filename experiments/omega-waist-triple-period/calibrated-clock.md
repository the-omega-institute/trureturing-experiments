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

## Reproduction

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O calibration-replay.rs -o /tmp/waist-calibration
/tmp/waist-calibration
```
