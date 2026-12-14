# The $X^2+4X+2$ certificate for #8453

Let $X=(1-c)/2$ and $g=X^2+4X+2$. For the fixed native seed, reader and alphabet at shared retention, every nonempty signed matching word whose comparison vanishes modulo $(5,g)$ has the form $P31$ or $P32$, with $P$ a word over $\{1,2\}$. Thus any matching word with two or more row-3 entries is excluded for a primitive minimal relation divisible by $g$ modulo 5. The same exclusion holds for words with no row 3, and for words whose only row 3 is earlier than the penultimate position. This extends the R602 endings `31231` and `32132`. The conclusion also applies when $g$ is a repeated factor modulo 5.

## Shortest additional suffixes

The four two-row suffixes `11`, `12`, `21`, `22` each certify nonvanishing modulo $(5,g)$ after an arbitrary rooted prepend. Both matching one-row suffixes have actual modulo-25 collisions, so two rows is the shortest length for an additional nonvacuous suffix that excludes all lifts. Within the R602 terminal-triple families `231` and `132`, the shortest additional suffixes that exclude all lifts are respectively `3231` and `3132`. Exact collisions below show that the three-row suffixes themselves still admit roots. [R602 source and receipts](inputs/suffix/PROOF.md) · [Exact suffix ledger](runs/final/stdout)

| New suffix | Eligible raw tagged inlets modulo 5 | Zero inlets |
|---|---:|---:|
| `11` | 127 | 0 |
| `12` | 101 | 0 |
| `21` | 105 | 0 |
| `22` | 123 | 0 |
| `3231` | 107 | 0 |
| `3132` | 103 | 0 |

## Exact roots of the remaining comparison tests

Write $G_{u,v}=X^2+(4+5u)X+2+5v$ for $u,v\in\{0,1,2,3,4\}$. The 11 entries below are precisely the lifts for which some nonempty signed matching word vanishes modulo $(25,G_{u,v})$. The five row-1 roots also occur on `1231` and `231`. The six row-2 roots also occur on `2132` and `132`. The remaining 14 lifts exclude every nonempty signed matching word. Positive examples in the table are the shortest by row length, with ties resolved lexicographically. The full ledger gives separately addressed native witnesses for each ending and matching tag that has a collision. [Root and witness ledger](runs/final/stdout)

| Digits $(u,v)$ | Coefficients $(A,B)$ in $X^2+AX+B$ | Shortest witness |
|---|---|---|
| $(0,4)$ | $(4,22)$ | `1111111131` |
| $(1,1)$ | $(9,7)$ | `11111131` |
| $(2,3)$ | $(14,17)$ | `11111111111131` |
| $(3,0)$ | $(19,2)$ | `111131` |
| $(4,2)$ | $(24,12)$ | `111111111131` |
| $(0,0)$ | $(4,2)$ | `1111111111132` |
| $(0,3)$ | $(4,17)$ | `1111132` |
| $(2,0)$ | $(14,2)$ | `111111111111132` |
| $(2,1)$ | $(14,7)$ | `111111132` |
| $(3,2)$ | $(19,12)$ | `11111111132` |
| $(3,3)$ | $(19,17)$ | `11132` |

## Why the finite graphs cover all lengths

Each row applies the integral pinch and square to the five raw coordinates $(u_0,v_0,z,h,k)$ starting at $(4,1,2,0,0)$. Read the comparison $H_W=10z-2u_0-12v_0-7(h+k)$. The quotient arithmetic uses the basis $1,X$ with $X^2=-AX-B$. The pinned 64 generator matrices recover 576 frames and 36,864 addressed transitions. Their 24 rooted frame subsets agree at all 72 edges with the archived 16-tag quotient, with matching tags $0,2,4,10$. The signed reader identity and the bound of 2 for other frames reduce any nonempty squared-score tie at $196/25$ to a matching word and $H_W(X)=0$. [Signed comparison](inputs/suffix/inputs/r599/r597-primitive.md) · [Archived frame model](inputs/audit/inputs/r599/frame-model.json) · [Native transfer](inputs/bridge/inputs/r601/Mod25Bridge.lean)

Modulo $(5,g)$, take the exact 315 raw tagged states from R602. Record the last two rows (the whole word at lengths zero and one) and the number of row-3 entries capped at two. Closing the augmented seed under all three rows gives 739 states and 2,217 edges. The matching zeros are the seed and four classes with one row 3 and final pair `31` or `32`. Induction on the word length gives the asserted shape. Reduction from any $G_{u,v}$ quotient preserves zeros, so only words of this shape enter the second check.

For each lift, close the rooted state under rows 1 and 2, retaining the five raw residues, tag and up to two trailing rows of $P$. Each graph has 32,455 states and 64,910 side edges. At every class, append `31` and `32` and apply the native matching test. This also supplies an exact residual membership test for a particular word. Run its prefix through the quotient and look up the resulting class in `zero_classes_packed` for its ending and tag. The integers $a+25b$ encode $a+bX$, and the last two entries in each class are the inlet tag and tail. Eleven lifts have 2,509 zero class-and-terminal-row pairs each. All 25 graphs are closed from the seed and use raw residues throughout. Breadth-first witnesses and direct substitution into the archived recurrence verify that each reported zero has a rooted realization. [Checker](certify.py) · [Complete residual ledger](runs/final/stdout)

At an algebraic $X$, primitivity and Gauss's lemma give $Q\mid H_W$ in $\mathbb Z[X]$ at a tie. A factor of $Q$ modulo 5 or 25 must then also divide $H_W$ in that same modulus. If $g$ is simple in $Q\bmod 5$, write $Q=gK+5E$ using an integral representative $K$ of the quotient. The unique linear residue $J$ with $JK=E\bmod (5,g)$ gives the monic lift $g+5J$ dividing $Q\bmod 25$. For repeated $g$, a modulo-25 exclusion uses the explicit lift divisibility hypothesis. This is the quotient specialization of the archived comparison bridge. The archived scalar-root consumer applies to $X=12$ modulo 25. [Native transfer](inputs/bridge/inputs/r601/Mod25Bridge.lean)

The roots describe modular compatibility. Whether a compatible word realizes a real tie at the global crossing, the arithmetic type of the crossing, and strict finite overshoot remain open. The empty word gives squared score $196/25$.

## Replay

Run `python3 -IBS certify.py` in this directory. The `--independent` run uses the archived coefficient-pair recurrence for every modulo-25 transition. The source manifest holds the original paths and SHA-256 digests. Each run directory holds the exact command, working directory, stdout, stderr and exit. The initial run expected gate commit metadata inside the frame JSON. The successful check binds the frame bytes to the archival digest and checks the original seed and gate identities. [Source manifest](inputs/manifest.json) · [Packed replay](runs/final) · [Coefficient-pair replay](runs/independent) · [Initial run](runs/initial)
