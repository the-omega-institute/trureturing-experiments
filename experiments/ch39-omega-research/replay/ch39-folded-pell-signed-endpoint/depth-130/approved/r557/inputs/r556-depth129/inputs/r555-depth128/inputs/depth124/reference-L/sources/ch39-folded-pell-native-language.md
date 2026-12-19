# The exact native terminal language of the fixed Pell experiment

A 16-state minimal automaton decides which chronological retained-row
words have a native realization with the original signed Bell readout.
Every realization of a rejected word has absolute score at most 2.
For each pinching strength, a compact system of three Pauli-coordinate
maps and the automaton give the exact supremum over native histories.

The model is the definite-sheet seed `(2,1,1,-2)`, the 64 addressed J.5
gates, shared retention `c = 1 − η ∈ [0,1]`, and the fixed sheet-blind
readout `B = ZZ + ZX + XZ − XX`. Use the same pinch and normalized
square after each addressed gate. [Protocol](ch39-folded-pell-positive-pinching.md) ·
[Pauli transport](ch39-folded-pell-all-depth.md) ·
[Threshold candidate #3750](ch39-folded-pell-threshold.md)

## The 16-state machine

Start at 0 and accept at **0, 2, 4, 10**. Read rows in beat order.
Acceptance means that the accumulated frame `Γ` can satisfy
`ΓᵀBΓ = B`. Allowing `ΓᵀBΓ = −B` as well gives the same language.

| State | Row 1 | Row 2 | Row 3 | Accepts |
| ----: | ----: | ----: | ----: | :-----: |
| 0 | 1 | 2 | 3 | yes |
| 1 | 4 | 5 | 6 | |
| 2 | 0 | 5 | 7 | yes |
| 3 | 0 | 8 | 6 | |
| 4 | 9 | 10 | 9 | yes |
| 5 | 1 | 10 | 11 | |
| 6 | 1 | 12 | 9 | |
| 7 | 13 | 2 | 11 | |
| 8 | 13 | 12 | 3 | |
| 9 | 4 | 14 | 14 | |
| 10 | 4 | 14 | 14 | yes |
| 11 | 15 | 5 | 14 | |
| 12 | 15 | 14 | 6 | |
| 13 | 15 | 8 | 7 | |
| 14 | 9 | 10 | 9 | |
| 15 | 9 | 12 | 11 | |

For a frame `h`, let `r(h)` be the preimage of laboratory row 1 in the
signed Pauli square of the all-depth experiment. The laboratory
diagonal projection pulls back onto the span of the identity and
that row. The frame advances from `h` to `gh` before the pinch,
and normalized squaring commutes with orthogonal conjugation.
If `E` is the full endpoint set of a word, appending row `r` gives
`{gh : h ∈ E, g is one of the 64 native gates, r(gh) = r}`.
Starting from `{I}`, induction in both directions gives the exact set of
native endpoints at every length.

The original generator closure has 576 frames, with 192 for each
retained row. There are eight frames for each sign of `B`, four each
in rows 1 and 2. The replay closes all 24 reachable endpoint subsets
and checks their 72 transitions against the displayed quotient.
Each subset meets the positive stabilizer exactly when it meets the
union of the two stabilizers. All 16 quotient states occur, and
backward refinement from opposite acceptance labels distinguishes
all 120 pairs by a finite continuation. This proves minimality over
the three retained-row symbols.

For every `n ≥ 1`, the histories `(13)^n2` and `(23)^n1` are rejected.
The repeated pairs reach fixed states 6 and 7, and the tails lead to
12 and 13. Exchanging rows 1 and 2 swaps the coefficients `a,b`
below and preserves the arm sum. For `3333 1^n 32`, the state before
the final `32` is 9 for odd `n` and 4 for even `n`. The tail takes
them to 10 and 14 respectively. Consecutive values of `n` give
opposite acceptance with an arbitrarily long common suffix.

## Exact Bell scores

Write the co-moving payload as `P = (I + x(A+D) + aF + bN + zQ)/4`
in the all-depth Pauli basis, with seed `p₀ = (4/5,3/5,3/5,1)`.
The map $f_r$ first retains `a`, `b`, or `(x,z)` for row 1, 2, or 3,
respectively, scaling all other coefficients by `c`. It then sends
the resulting tuple to

$$
\frac{2\bigl(x(1+z),\ a+bz,\ b+az,\ z+x^2+ab\bigr)}
     {1+2x^2+a^2+b^2+z^2}.
$$

The recurrence preserves nonnegative coordinates. The row pinch
and normalized square preserve positive semidefiniteness and trace
one, so each coordinate is at most one. The score of a realization
is `tr(ΓᵀBΓ P)` at the word's co-moving tuple. Set
`L(p) = 2x+a+b`.

- A distinct cross center shares at most two axes with the payload
  support `A,D,F,N,Q`, including `Q` when it occurs on an arm of the
  transported cross. Each expectation is bounded by one in magnitude.
- A matching center has signs on `x,x,a,b`. Opposite signs on the
  two `x` terms give at most `a+b ≤ 2` in magnitude. Equal signs on
  the `x` terms and opposite signs on both remaining arms give
  `|2x−a−b| ≤ max(2x,a+b) ≤ 2`. If the `a,b` signs were mixed with
  equal `x` signs, the PSD blocks give
  `2x+|a−b| ≤ (1+z)+(1−z) = 2`. The replay finds zero frames of this
  type. The block bounds use the `Q=+1` disk
  `(2x)^2+(a+b)^2 ≤ (1+z)^2` and the `Q=−1` inequality
  `|a−b| ≤ 1−z`.
- Four equal signs are precisely `ΓᵀBΓ = ±B` and yield absolute
  score `L(p)`.

For each accepted endpoint subset, the replay also checks the full
linear score forms. In states **0 and 2**, every form is bounded in
absolute value by `L(p)` and a positive Bell endpoint attains it.
In states **4 and 10**, the additional forms have magnitude bounded
by `x+z`, and each subset attains `x+z` in absolute value. Thus the
exact per-word absolute maximum there is `max(L(p), x+z)`.

This corrects the R489 worker3 per-word maximum. With `c=1/10^8`,
the word `333311` ends at 4 and
`4/10^31 < x+z−L(p) < 5/10^31`. The addressed word
`(0,1), (0,0), (0,0), (0,0), (1,0), (0,0)` realizes the higher
score in the original matrix dynamics, with addresses indexed from
zero in lexicographic order of the quaternion vector signs.

## Compact dynamical reduction

At fixed `η`, let $K_q$ be the closure of the finite-word tuples
reachable at state $q$ from $(0,p_0)$. The sets are compact as
closed subsets of the nonnegative trace-one PSD coefficient domain
in $[0,1]^4$. Each $f_r$ is continuous because its denominator is at
least one. It follows that the family $(K_q)$ is the least closed
family containing $p_0$ at state 0 and satisfying
$f_r(K_q) \subseteq K_{\delta(q,r)}$. Indeed every such family
contains the finite-word tuples and their closures, and continuity
gives the inclusions for the closures themselves.

Put $K_\eta = K_0 \cup K_2 \cup K_4 \cup K_{10}$. Then

$$
\sup_{\text{finite native words}} |S| = \max_{p\in K_\eta} L(p).
$$

The empty word supplies `L(p₀)=14/5`. Rejected words and the
additional accepted-word contribution `x+z` are bounded by 2,
so the native supremum equals the supremum of the accepted arm
sums. Continuity identifies that supremum with the compact maximum.
Common pre-setting mixtures of completed histories obey the same
bound by linearity and the triangle inequality. A strict excess
over `14/5` on $K_\eta$ implies a strict excess on a finite accepted
word by density. Consequently
$\eta_{\sup} = \sup\{\eta\in(0,1] : \max_{p\in K_\eta} L(p)>14/5\}$.

## Exact replay

From the repository root run

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-native-language.py
```

The standard-library replay checks the closure, all quotient edges
and state pairs, the signed Bell forms, and the matrix identities
behind the recurrence by comparing its homogeneous quadratic
coefficients. It checks the infinite rejection families through
their finite state identities and replays the score examples using
exact integers and rationals. The induction, PSD bounds and
compactness argument above establish the all-depth claims.
Evaluating the compact maximum and locating its last strict
exceedance remain open.
