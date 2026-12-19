# R571 finite cut and route cover for #8453

The finite cut and route cover pass review. At the full accepted fixed-strength Pell depth-tail crossing `tau`, every remaining finite weak hit has depth at least 261. The two necessary endings have length 257.

## Hypotheses and conclusion

Use seed `(2,1,1,-2)`, initial chart state `(R,s²,t,h)=(3/4,0,0,0)`, root tag 0, and a single retention `c=1-tau` for the entire native word. A weak hit has fixed sheet-blind squared Bell score `H >= 196/25`, including equality. The full accepted depth-tail supremum is `196/25` at `tau`. Use the inherited closed R567 strength band and terminal-ratio window `J+` with the exact rational endpoints in the receipt. The inherited exclusion through depth 153 leaves eight length-153 cylinders. Physical even words use the literal row labels and tag 4. Physical odd words exchange rows 1 and 2 throughout and use tag 10. [Independent receipt](independent-boundary.json)

R569 starts from those same eight cylinders. Its 105 depth layers contain 578 comparisons. Strict comparison with the admitted profile `P9` excludes 386 cylinders and every older extension of each. The other 192 records check the rooted stops and carry forward all three one-row prepends wherever another layer is needed. I checked every layer transition, disposition, and final word identity and reproduced the original R569 receipt byte for byte. The result leaves exactly two depth-257 endings and excludes the corresponding rooted stops through depth 257.

Let `U=132231`, `B=13223231`, `D=B U^3`, `E6=13 F` and `E7=B U^4 E6`, with `F` the exact common 150-row suffix of the eight R567 words. The two even-normalized endings are `131 U^3 D^2 E7` and `231 U^3 D^2 E7`. At depths 258, 259 and 260, the one-, two- and three-row prepends exhaust the two surviving cylinders. All reach the required accepting tag. The separate arithmetic checked them over the entire original closed strength band against the entire original `J+`.

| Depth | Rooted stops | Strict lower bound on distance from original `J+` |
| --- | ---: | ---: |
| 258 | 6 | 0.07746788 |
| 259 | 18 | 0.12241840 |
| 260 | 54 | 0.020002625 |

At every remaining depth the two suffixes preserve the native acceptance route for all rooted older prefixes of the corresponding parity. An odd-length older prefix reaches one of `1,2,3,9,10,11,12,13`. Either literal ending then reaches 4 at even total depth. An even-length older prefix reaches one of `0,4,5,6,7,8,14,15`. Either reflected ending then reaches 10 at odd total depth. The inherited cuts at 236, 210, 184, 152 and 0 rows before the terminal are linked chronologically by `D,D,B U^4,E6` in the even normalization. The possibility that an arbitrary older prefix realizes a single physical orbit with a weak hit at the crossing remains open. The finite-cut argument uses the full inherited rectangle. R571's narrower slope, curvature and coupled analytic estimates lie outside this review.

## Independent computation

In the co-moving Pauli representation the seed coefficients `(x,a,b,z)` are `(4/5,3/5,3/5,1)`. Each row retains respectively `a`, `b` or `(x,z)` and scales the other coefficients by `c`. I propagated the normalized square directly in these four coefficients and evaluated `R=(a+b)/(2x)` after the last row of each physical word, including explicit reflection at odd depths. This code uses its own outward integer intervals. Every block of eight rows propagates an interval Jacobian with respect to the four coefficients and the common retention. The integral mean-value bound propagates the error about the midpoint trajectory to the next block. The midpoint trajectory itself has outward bounds. This encloses every retention in the closed interval. The verifier does its arithmetic independently of the inherited ratio and transverse recursion or matched secants.

The native gate replay verifies the Pauli recurrence coefficientwise and binds the retained-row language to 64 native gates, 576 frames and 36,864 generator transitions. In tags 4 and 10 the native maximum admits the additional `x+z` branch, whose absolute score is at most 2 by the coefficient bounds. The only branch that can reach `14/5` is the matched Bell branch. I checked the transition table and seed identity against the pinned native language source. The original R570 and R571 sign receipts share the R567 exact endpoints, threshold and cylinder endings. Their preterminal score comparisons carry the same fixed-strength and matched-ratio premises. The rooted stop proof uses the terminal ratio and inherited cover.

The replay source and receipt include all 78 literal physical words, accepting tags, terminal bounds and margins. The pin manifest records the original native envelopes, terminal statuses, carrier exits, sentinels, sources and receipts. [Independent verifier](verify_boundary.py) · [Independent receipt](independent-boundary.json) · [Input pins](input-pins.json)
