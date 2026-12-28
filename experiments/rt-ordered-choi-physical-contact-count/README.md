# RT gauge rigidity and sharp physical ordered-Choi contact count

Companion to the source-theories mathematical proof `RT_ORDERED_CHOI_PHYSICAL_CONTACT_COUNT.md`, extending #1472 and #1474.

- `python3 gauge_cap_replay.py`: author, exact rational gauge classification, sparse Gram overlap and integer cap obstruction.
- `python3 independent_replay.py`: independent exact gauge, Gram and mixed-rank integer cap controls.
- `python3 mixed_rank_sharp_replay.py`: exact one-deficient sharp construction for N=4 through 7, adapting the #1474 basis solver and height avoidance.

All replays are exact Fraction/integer arithmetic; the universal cofactor-height exclusion of every smaller span follows the manuscript proof, not just sampling. Every N≥4 actual integer-branch instance in the ordered Choi diagonal-gauge family with arbitrary Schmidt ranks and caps≤1 can compress the fixed-price certificate to at most binom(N,2)+N contacts on its positive-priced row, and this worst-case bound is attained by an anchored network with one deficient label. This is not unrestricted RT. The full moment-space rank is a distinct linear algebra quantity, not a physical minimum.
