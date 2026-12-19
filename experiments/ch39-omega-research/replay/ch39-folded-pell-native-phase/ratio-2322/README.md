# Depth-124 physical 2322 terminal-ratio cut

At the archived fixed-strength tail crossing $\eta=\tau$, all **1,020,160** residual rooted joins with the physical suffix beginning `2322` satisfy $H_w(\tau)<196/25$. The conditional ceiling drops from **4,278,784** to **3,258,624**. The remaining ceiling lies under the physical suffix beginning `1322`. [Exact receipt](receipt.json)

## Scope and terminal test

The comparison starts from $qq^{\mathsf T}/10$ with $q=(2,1,1,-2)$ and native root tag 0. Each chronological row pinches and then trace-normalizes the square at the same strength. $H_w$ maximizes the squared expectation of $ZZ+ZX+XZ-XX$ over realizations of the physical row word by the 64 J.5 addresses.

The inherited R547 weak-hit reduction applies under $H_w(\tau)\ge196/25$. Its transport to an earlier strength gives a strictly positive log-score increment even for equality at $\tau$. A weak hit therefore has 42 centers and terminal ratio in the closed outward window $J^+$, with endpoint numerators
$$
340812054696626934419691248504601621552,\qquad
340812054696626934419691248567679116636
$$
on $2^{128}$. The replay checks the terminal window against the landed phase inputs and both approval receipts, and checks the strict ratio bounds for 41 and 43 centers. Monotonicity of the gain bounds in the center count covers the other counts.

The row-50 split uses the literal suffix

~~~text
23223231132231132231132231132232311322311322311322311322311321321321231231
~~~

The suffix has 25 centers, leaving 17 centers and 33 sides in the prefix. The DFA reachable set at row 50 is $\{0,4,5,6,7,8,14,15\}$. Each reachable tag maps to accepting tag 4 under the physical suffix and rejecting tag 14 under its side exchange. Each join counts one rooted physical word.

The native census reuses the byte-for-byte R550 signed recurrence and interval checker. It starts each word at $(R,s^2,t,h)=(3/4,0,0,0)$ and uses the same outward boxes for $c=1-\eta$ and $e=\eta/(2-\eta)$ at all 124 rows. These boxes contain the parameter pair for every fixed $\eta$ in the closed strength bracket. The center update uses $h'=th$, and side row 2 uses $h'=-jg$. The literal orientation determines the sign of $h$ used in the next side gain. Every operation rounds outward on $2^{-56}$, and classification uses strict inequalities against an outward enclosure of $J^+$.

The replay reproduces every R550 census row and cross-checks each direction and gap against R549. It evaluates the four gap witnesses through the landed signed recurrence on its $10^{-165}$ grid and checks side-exchange symmetry at every step. The minimum certified separation from $J^+$ over the whole strength bracket is $463650613275/2^{56}$. At $\eta=\tau$, strict separation contradicts the inherited necessary ratio condition, giving the strict Bell conclusion. The uniform bracket claim concerns the terminal ratio. [Native census](census.cpp) · [R549 receipt](r549-ratio-receipt.json) · [R550 audit receipt](r550-audit-receipt.json)

## Census and disjointness

The phase $(z,u)$ counts adjacent side pairs and equal adjacent side pairs in the 50-row prefix. Positive internal center gaps, unequal zero gaps, the side choices, and the two end gaps uniquely specify the word. The native enumerator visits those choices and only passes prefixes with at most one trailing center to the terminal-ratio test. Removing two final centers from a prefix ending in `33` preserves its phase. The landed class-size function therefore counts the full cell at length 50 with 17 centers and the prior `33` cut at length 48 with 15 centers. The audited tie module's root-tag dynamic program also checks the counts by phase, cut tag, and final center context.

| Phase | Full cell | Prior `33` cut | Below $J^+$ | Above $J^+$ | Overlap |
|---|---:|---:|---:|---:|---:|
| $(30,30)$ | 3,237,888 | 2,222,080 | 1,015,808 | 0 | 0 |
| $(31,31)$ | 19,584 | 15,360 | 4,182 | 42 | 0 |
| $(32,31)$ | 1,152 | 1,024 | 128 | 0 | 0 |
| **Total** | **3,258,624** | **2,238,464** | **1,020,118** | **42** | **0** |

The replay reproduces the earlier tie receipt byte for byte and rebuilds its residual ledger. The new keys are disjoint from the 29 earlier full-phase keys and the 32 keys from the 14 full-suffix Bell cuts. At this literal suffix the landed one-run key is $(32,32)$, which also contains the R541 sample for this suffix. The partial Bell cut shares the three new phase keys and requires the prefix to end in `33`. The new prefixes have at most one trailing center, so their intersection with that partial cut is empty.

The separately audited coarse screen has two excluded row-50 contexts for this suffix. Context `121` requires two unequal adjacent side pairs. Context `321` requires both a positive internal gap and an unequal adjacent side pair. Neither occurs in the three target phases. The replay checks this disjointness against the enumerated contexts and the pinned coarse-screen bounds. The individual row-50 inlet test finds 1,019,920 ratios below the inlet and 240 inside it, and all these words enter the same terminal-ratio subtraction once.

## Reproduction

Use Python 3.10 or later and a C++17 compiler with signed 128-bit integers and the undefined-behavior sanitizer. The C++ build is temporary and lives beside the replay. The two input modules can reside in their normal sibling directories or in the pinned research archives. The prior replay also pins its matched arithmetic, phase data, and endpoint inputs.

From the experiments repository root, run

~~~bash
set -euo pipefail
port=experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/ratio-2322
env -i PATH=/usr/bin:/bin LC_ALL=C python3 -IBS "$port/replay.py" | cmp - "$port/receipt.json"
~~~

[Replay](replay.py) · [Full depth-124 closure replay](../closure-124/README.md)
