# Joint affine point residues modulo 25

For the fixed Pell seed `(4,1,2,0,0)` in coordinates `(u,v,z,h,k)`, use the native chronological pinch and square over `ZMod 25`. The point is a residue of `X = (1-c)/2`, with the same parameter in every row. The comparison is `10z - 2u - 12v - 7(h+k)`. Side rows 1 and 2 are the possible signed matching terminals in the native reduction. All three rows may occur in the prefix.

| Base | Lift digits proved | Joint states | Joint edges | Remaining lift | Shortest comparison zero |
| --- | --- | ---: | ---: | ---: | --- |
| 2 | 0, 1, 2, 3 | 285 | 855 | 22 | `31` |
| 4 | 1, 2, 3, 4 | 313 | 939 | 4 | `31` |

The theorem covers the eight point residues 2, 7, 12, 17, 9, 14, 19 and 24, for every finite prefix followed by a side row. At 22 the raw state after `31` is `(14,9,5,11,16)`. At 4 it is `(16,11,10,9,14)`. Both comparisons are zero modulo 25. In Lean the chronological rows `31` are encoded by the indices `2, 0`.

## Normalization

A residue $a$ is a unit exactly when its representative is nonzero modulo 5. For any state with a unit coordinate, choose the first such coordinate and divide every coordinate by it. A common unit multiple preserves the pivot position and yields the same normalized state. For an affine state $a+5d b$, the pivot position is independent of $d$ because the reduction modulo 5 is constant. If $ac=1$, then
$$
(a+5d b)(c-5d b c^2)=1
$$
in `ZMod 25`. Products stay affine because $5^2=0$. Hence the pinch, square and first-unit normalization preserve affine dependence wherever the pivot exists. Lean proves the unit criterion and the affine multiplication and inversion identities. The executable replay checks that the first-unit pivot exists and the normalized successor agrees at all five digits on every edge. It also checks normalization after multiplication by every unit.

The row map is homogeneous of degree two and the readout is linear. Thus a unit multiple of a prefix stays a unit multiple of its representative after a row. Lean verifies the seed equation, successor bounds, the unit property of the first coordinate selected by the pivot rule, and the raw-to-representative equality for every table edge and digit. It checks the two side readouts at all eight successful points. Induction on the full list of prefix rows then proves the infinite family of finite-word exclusions.

## Exact representation

Each row has 67 bits, in low-to-high order. The source groups 16 consecutive rows per arbitrary-precision `Nat` literal. It uses 18 literals for the base-2 table and 20 for base 4. The decoder shifts and takes a power-of-two remainder, so the representation keeps all 67 row bits. The final chunk holds only the remaining rows, and every checked index lies within the original row count.

| Bit starts | Width | Meaning |
| --- | ---: | --- |
| 0, 5, 10, 15, 20 | 5 each | The five least representatives at digit 0, each in 0 through 24 |
| 25, 28, 31, 34, 37 | 3 each | The five residues of the slope divided by 5, each in 0 through 4 |
| 40, 49, 58 | 9 each | Successor indices in chronological row-label order |

Both endpoints from the root closure agree modulo 5. For each coordinate the stored slope is `((right-left) mod 25)/5`, using exact integer division. Interpolation is `baseCoordinate + 5*digit*slope` in `ZMod 25`. The successor index is shared by all five digits. The pivot factor is recovered by recomputing the raw step, so it needs no table field. A valid successor index is proved separately from the successor equation. The generator checks exact round-trip decoding and establishes projection counts through independent raw-state traversals. The Lean proof checks closure from the seed using the native recurrence and the decoded table. For coverage it suffices that every successor has a certified index.

## Transfer and scope

The native transfer uses a nonempty addressed word over the fixed 64 gates, a single real $c$ in `[0,1]`, and a primitive integral polynomial $Q$ that is irreducible over the rationals. If $Q((1-c)/2)=0$ and $Q(r)=0$ modulo 25 at any certified point $r$, its squared Bell score differs from $196/25$. Word `31` at the two exceptional points establishes a modular comparison zero. Real equality there, the global crossing, and finite attainment or strict overshoot at that crossing remain open. The R603 and R604 quadratic-factor results concern polynomial quotients and give separate obstructions.

## Provenance

`inputs/manifest.json` gives original paths, byte counts and SHA-256 digests for the snapshots. `runs/root` reproduces the exact original JSON. `runs/replay` and `runs/replay-chunks` report the same independent pointwise raw closure audit. The original root and prior review failures remain in the copied receipts. The first isolated Lean attempt hit the recursion limit at the long table literals. Its exact source and streams are under `runs`. Raising that limit yielded a checked one-row-per-literal version preserved as `runs/second-proof.lean`. Local Lean work here checks the standalone native mathematics. Books verification uses hosted CI.

To regenerate and check the isolated sources with the pinned Lean environment recorded in the receipts, run these commands.

```sh
python3 -IBS inputs/root/affine-residue-closure.py
python3 -IBS replay.py
bash check_lean.sh -o JointAffine.olean JointAffine.lean
bash check_lean.sh NativeConsumer.lean
```
