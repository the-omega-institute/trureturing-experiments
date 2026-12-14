# First-failure bracket for rooted native suffix `122`

The first-failure infimum lies in **[0.819203862, 0.819203874918221340]**. The bracket has width **0.000000012918221340**.

## Scope and lower endpoint

Start on sheet 0 at the Pell seed `(2, 1, 1, -2)`. Fix one retention \(c\) throughout the history. Take any finite native gate prefix that ends at quotient tag 0, including the empty prefix, and any native realization of the chronological retained rows `122`. The suffix follows tags \(0\to1\to5\to10\).

For every such history the absolute laboratory Bell score is strictly below \(2799/1000\) throughout the closed band **[0.819160, 0.819203862]**. First failure is the infimum of retentions in **[0.819160, 0.819203874918221340]** at which some history in scope has absolute laboratory Bell score at least \(2799/1000\). The real retention parameter is taken in the coefficient chart. Every rational retention is realized by the native integer weights \((\operatorname{den}c,\operatorname{num}c)\) on diagonal and off-diagonal entries because their common scale cancels in square normalization.

The baseline covers **[0.819160, 0.8192037]**. The centered interval increment covers **[0.8192037, 0.819203862]** and adds a necessary minus-trace inequality for nonbare prefixes ending in `31`. It treats the empty and bare `31` prefixes directly and covers the remaining cases with closed interval subdivision. The score comparison and the PSD bound of 2 for the other tag-10 readout apply to every native lift. The baseline also contains the earlier 163-beat witness at \(0.8192038750\). [Baseline proof](approved-122/README.md) · [Increment proof](approved-122-extension/README.md) · [Original increment proof and commands](approved-122-extension/original/predecessor-bound.md)

## Upper endpoint

The fixed addressed witness uses 396 prefix beats and 3 suffix beats, ending on sheet 1. It uses

$$
c=\frac{40960193745911067}{50000000000000000}=0.819203874918221340.
$$

At this retention the signed laboratory score exceeds the cap by a value in the inclusive enclosure **[0.000000000000000000091525222147406908544774, 0.000000000000000000091525222147406908544775]**. The independent replay verifies the physical addresses, the retained row at every beat, both state recurrences and the four addressed terminal measurements. The integer-interval replay also enumerates all native lifts of this row word and certifies a negative margin for their maximum absolute score at \(0.819203874918221339\). That sign applies to the fixed row word. [Prefix](upper/original/witness-prefix.txt) · [Original witness proof and commands](upper/original/witness-proof.md) · [Original all-frame data](upper/original/exact-native-all-frames.json) · [Independent proof and commands](upper/original/replay-proof.md) · [Independent data](upper/original/replay-396-data.json)

## Reproduce

Use Python 3.10 or later with assertions enabled and GNU C++17 with
128-bit integers and UBSan. Run from the Experiments repository root.

~~~sh
folder=experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122/first-failure
python3 -EBS "$folder/replay.py"
~~~

Use the optional argument **lower** or **upper** to run a single endpoint.
The scripts check the existing model suppliers against the ten Git blobs
from [Experiments #3806](https://github.com/the-omega-institute/trureturing-experiments/pull/3806).
The lower scripts reproduce the reports for the uniform predecessor
cuts. The upper scripts regenerate the all-frame integer report and use
it to replay both independent full-matrix decimal precisions. They check
all three output digests against the reviewed reports.
