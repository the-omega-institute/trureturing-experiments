# Exact mixed-rank one-auxiliary full-unit cap completion

Run `python3 replay.py`. Independent complete proof and replay PASS. General fractional denominator completion with explicit capacity condition and one mixed-rank full-original/deficient-aux binary row; both-floor true rank-one product, exact integer remainder, greedy square singleton rows. Same reference, all source caps 1, exact connected price forcing. Improves #1531 carrier row count, not a duplicate of the prior unit-cap existence.

41,142 general denominator tests (max150 incl b>k), 82,284 greedy compressions; 43 actual full-unit profiles m3..45, max auxiliary depth1. On matched prior m3..30, source count 115,590→1,274, filler rows114,722→406, singleton multiplicity250,232,109→3,581 actual greedy rows, same target/anchor and physical threshold. Four-squares theorem gives ≤18m−24 total row existence; greedy explicit O(m log m). This is incidence row/column count, not representation dimension or unrestricted RT.
