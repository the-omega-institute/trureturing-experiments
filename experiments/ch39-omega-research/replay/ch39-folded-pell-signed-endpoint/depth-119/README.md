# Rooted Pell equality exclusion at depth 119

At the full accepted fixed-strength tail crossing \(\tau\), every accepted native word from physical root 0 with exactly 119 chronological rows has squared Bell score \(H_w(\tau)<T=196/25\). Use the definite-sheet seed \(qq^{\mathsf T}/10\), \(q=(2,1,1,-2)\), all 64 J.5 addresses, retention \(c=1-\tau\) for every row, pinching followed by trace-normalized squaring, and the sheet-blind \(ZZ+ZX+XZ-XX\) readout. The seed chart is \((R,k,t,h)=(3/4,0,0,0)\) with \(k=s^2\).

## Localization from the weak score premise

Suppose \(H_w(\tau)\ge T\). The eligible squared arm is \(4(1+R)^2(1-k)/((1+R^2)(1+t)^2)\). The other absolute score forms are bounded by \(2\). Nonnegative \(k,t\) and \(100(1+R)^2-196(1+R^2)=8(4R-3)(4-3R)\) force \(R\in[3/4,4/3]\). The inclusive terminal eligibility and early whole-guide cuts leave a canonical length-40 ending at tag 10 and its exchange at tag 4. At depth 119 every word extends beyond the early splits. The replay calls the landed early localization checker with the depth-119 strength pins and regenerates the early signed bounds through its producer. [#3800 inclusive localization](https://github.com/the-omega-institute/trureturing-experiments/pull/3800)

Let \(F_w(\eta,x)\) be the matched log score at strength \(\eta\) and terminal \(R=\exp(x)\), with zero transverse inlet and variable positive inlet ratio. At the native terminal ratio it agrees with the native log score. Write \(e=\eta/(2-\eta)\). The guide optimizer lies in \([801/800,100193/100000]\), where the fixed-terminal bound \(\partial_e F_w\le-2/5\) transports the earlier cap \(T+m\), \(m=1.03361265\cdot10^{-47}\), from the comparison pin \(\alpha<\tau\) to the optimizer at \(\tau\). The log curvature \(F_{xx}\le-3/10\) and \((20/3)m/T<(3\cdot10^{-24})^2\) place the native log ratio within \(3\cdot10^{-24}\) of that optimizer. This puts \(R\) inside the derivative domain \([5/6,6/5]\).

Hold the native \(x\) fixed and transfer to \(\alpha\). Then \(F_w(\alpha,x)\ge \log H_w(\tau)+(2/5)(e(\tau)-e(\alpha))>\log T\), including a hypothetical tie at \(\tau\). At \(\alpha\), the cap and curvature again give a \(3\cdot10^{-24}\) distance to the guide optimizer. The matched transfer bound and trial slope put the log ratio within \(3\cdot10^{-24}+9.2\cdot10^{-22}+10^{-25}<10^{-21}\) of the reference trial, inside the wide three-pair window. [#3800 transport and trial bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/3800)

## Signed suffix cover

For a comparator \(P\) realized at strength \(\tau\) and the same terminal \(R\), the full accepted tail maximum gives \(H_P(\tau,R)\le T\). A strictly negative signed upper \(U_P\) implies \(\log(H_w(\tau)/T)\le U_P-\log(T/H_P)<0\). The three-pair ledger cuts 39 leaves against \(A\) and 169 more by direct or rebased comparison against \(C\). Three canonical length-49 cylinders and their exchanges remain. For each, a hit requires
\[
\frac3{20}(x-x_{*,C})^2\le \log(T/H_C(\tau,R))\le \log(H_w(\tau)/H_C(\tau,R))\le U_C .
\]
The ledger bounds \((20/3)\max U_C < (4.627\cdot10^{-29})^2\). Its signed slope and curvature put the log optimizer for \(C\) within \(3.4\cdot10^{-42}\) of \(\log R_0\), where \(R_0=1.00155661247005355152590421080527037820301919654065\). Thus \(R\) must lie in the closed window \(J\), obtained by rounding \([R_0/(1+2d),R_0(1+2d)]\) outward on the \(10^{-105}\) grid, with \(d=4.627\cdot10^{-29}+3.4\cdot10^{-42}\). [#3791 three-pair cover](https://github.com/the-omega-institute/trureturing-experiments/pull/3791)

The complete cover on \(J\) has 107 cuts with strictly negative uppers against \(D\) and 58 canonical length-74 leaves with their exchanges. Depth 119 extends beyond every internal split. The comparison bounds hold over earlier transverse inlets at the fixed terminal ratio of the rooted word. The replay checks both partitions and verifies that the length-74 leaves are exactly the reported frontier. [#3794 tight-gap cover](https://github.com/the-omega-institute/trureturing-experiments/pull/3794)

## Rooted parity and forward ratio check

The 16-tag native automaton flips parity on each row. Its accepting tags are \(\{0,2,4,10\}\). All 45-row prefixes from root 0 land in the odd class. From odd cut tags, every canonical frontier word ends at 10 and every exchanged word ends at 9. From even cut tags the corresponding ends are 14 and 4. Thus there are \(58\cdot3^{45}\) tag-10 joins and zero tag-4 joins on the depth-119 frontier. Row exchange preserves \(R,k,t,H\), reverses \(h\), and exchanges the parity classes.

In the shared recurrence, the row-3 gain for \(R\) is \(c\) and the side-row gain is \((1+\epsilon e h)/(1-e)\), with \(\epsilon=1\) for row 1 and \(\epsilon=-1\) for row 2. The \(h\) updates are \(th\) and \(\epsilon[(e+t)/(1+et)][(e+\epsilon h)/(1+\epsilon e h)]\), respectively. The native box has \(t\in[0,M]\), \(h\in[-M,M]\), \(M=137/10000\). Enclose each gain over the full closed strength bracket by propagating the \(h\) bound through the last three rows, allowing all \(t\) in its invariant interval at each step. Shorter contexts start from the seed \(h=0\). The replay uses the landed `row_data` \(h\) image, `gain`, native automaton and outward interval operations on a \(2^{-128}\) grid. [#3805 shared recurrence usage](https://github.com/the-omega-institute/trureturing-experiments/pull/3805)

Start at \(R=3/4\) and group the 45-row prefixes by the number of row-3 symbols and their final three rows. Extend each class by each row, multiply by its gain interval, and take the hull and sum multiplicities whenever the new class agrees. Induction encloses every rooted prefix ratio. Apply the 74 subsequent gains along each suffix in chronological order, updating the context after each row. Outward rounding retains every compatible ratio, including endpoints. All 67,338 terminal intervals are disjoint from the further outward-rounded \(J\).

| Check | Result |
| --- | ---: |
| Prefix classes | 1,161 |
| Tag-10 joins | 171,350,136,979,948,354,521,294 |
| Tag-4 joins | 0 |
| Joins strictly below \(J\) | 74,113,019,428,004,807,166,158 |
| Joins strictly above \(J\) | 97,237,117,551,943,547,355,136 |
| Minimum terminal separation in units of \(2^{-128}\) | 1992972318287783454093779441474282381 |

This contradicts \(R\in J\). The original independent replay also checked the frontier and join census against the landed backward ratio report, whose 50 closed root-ratio boxes have minimum distance \(486437626250097177331241306197673/10^{35}\) from \(3/4\). The forward proof covers all 58 canonical suffixes. [#3795 backward ratio report](https://github.com/the-omega-institute/trureturing-experiments/pull/3795)

## Inherited premises and scope

The proof uses the inherited native invariant box, unique positive terminal-ratio matching, differentiability, optimizer, curvature and fixed-ratio strength bounds, and the same-strength closure and realization of admitted tails with the full accepted tail maximum equal to \(T\) at \(\tau\). The replay checks root access, repeatable loops and accepting endings for \(A,B,C,D\) in both orientations. The fixed-strength realization theorem supplies positive ratio steering and convergence to the matched profiles. This permits signed comparisons uniform over the full transverse inlet box. The pinned adaptive report has a strict lower witness and strictly negative upper excesses for the inherited complement, adaptive cuts and depth-44 frontier at the strength pins. The strength interval encloses the crossing for the ratio calculation. The score conclusion is at \(\tau\) and exactly depth 119. [Landed tail and closure sources](https://github.com/the-omega-institute/trureturing-experiments/tree/ccafef7567f33b1e9e9fc793b1273d60d45e4f26/experiments/ch39-omega-research/replay)

## Replay

Use Python 3.10 or later with assertions enabled. Run from the repository root.

~~~sh
signed=experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint
python3 -EBS "$signed/three_pair_gap.py" > three-pair.json
python3 -EBS "$signed/tight_gap.py" > tight-gap.json
python3 -EBS "$signed/../ch39-folded-pell-global-tail/replay.py" --adaptive > adaptive.json
python3 -EBS "$signed/depth-119/replay.py" three-pair.json tight-gap.json adaptive.json > depth-119.json
printf '%s\n' 'b26dafc4f631bd0f9886ae4f0ff939a893fcfab26f66ec317aef894b724ba5d3  depth-119.json' | sha256sum -c
~~~

The verifier checks the three [report digests](inputs.json). Its output contains
the exact strength pins, the signed maxima, the rooted tag and center-count
censuses, and the nearest terminal interval for each suffix.


## Depths 120 through 123

The same inclusive localization and signed suffix cover apply across
these four depths. A 74-row suffix leaves a prefix with the same parity
as the full word. In odd parity the canonical orientation ends at
physical tag 10. In even parity the exchanged orientation ends at
physical tag 4. The gain bounds are invariant under exchanging rows 1
and 2, so the same interval computation certifies the required
orientation at either parity. In each case all classes are strictly
separated from the closed terminal ratio window.

Use the same three reports above. Supply the required depth to the
replay and compare the output digest with the corresponding row.

~~~sh
for depth in 120 121 122 123; do
    python3 -EBS "$signed/depth-119/replay.py" --depth "$depth" three-pair.json tight-gap.json adaptive.json > "depth-$depth.json"
    sha256sum "depth-$depth.json"
done
~~~

| Depth | Physical terminal tag | Separated classes | Output SHA-256 |
| --- | --- | --- | --- |
| 120 | 4 | 68,904 | c30b5489a0281b4f42b36906bebba0b21bc837eb28ce4b3580ad46139558c065 |
| 121 | 10 | 70,470 | f5f20e44bcc16346d12c5ed3d6118e5d96cbbeeda11c4afb2b012e9f12235343 |
| 122 | 4 | 72,036 | cfce27c85dbeb3ba39acc3bd529080909af9868402bf07eb5e63cdcc9f145618 |
| 123 | 10 | 73,602 | 18ec6c23a3fec09f2cf63e6f3bd0a85be1def7850fed421bf6fbb4f80c9946a9 |

## Depth 125

At the full accepted tail crossing, the inclusive transfer also excludes
squared Bell scores at or above 196/25 for every accepted root-0 word of
depth 125. The 51-row prefix ends at an odd inlet tag. Each of the 58
canonical depth-74 suffixes reaches accepting tag 10, and each exchanged
suffix reaches rejecting tag 9. The exact frontier has 76,734 prefix classes.
The replay puts 50,112 terminal ratio intervals below the closed window and
26,622 above it. The minimum gap is
`7826588559456600485330636453580766679 / 2^128`.

Use the three generated inputs with the same replay entry.

```sh
python3 -EBS "$signed/depth-119/replay.py" --depth 125 three-pair.json tight-gap.json adaptive.json > depth-125.json
sha256sum depth-125.json
```

The expected digest is `906ca1a2eb0ee21e7968bcae267de83fd1324ec31cc580bab91b9dffb18f2df7`. The result uses the same fixed Pell seed,
common retention, accepted root-0 language, and matching and realization
hypotheses as the depth-119 proof.

## Depth 126

The same inclusive weak-score transfer applies at depth 126. The 52-row
root-0 prefix ends at an even inlet tag. The exchange of each of the 58
canonical suffixes reaches accepting tag 4. Each canonical orientation
instead reaches rejecting tag 14. Side-exchange equivariance transfers the
ratio separation for the canonical intervals to the physical exchanges.

All 78,300 classes are strictly outside the closed terminal-ratio window.
There are 51,678 below and 26,622 above. The minimum gap is
`29096353062299160854745423032649403900 / 2^128`. The independent
center-count and terminal-tag certificate agrees on the exact word counts
on each side. With the same fixed-strength tail matching and realization
hypotheses, every accepted depth-126 word satisfies a strict squared Bell
bound below 196/25 at the crossing.

Run the same replay with `--depth 126`. The output SHA-256 is `a048f69d2a043b7e5ee5a8c920031a6beb289c156048f86c8f77e54054fdcebc`.

## Depth 127

Under the inherited fixed-strength, matching, invariant-box and accepted-tail
realization premises, every accepted root-0 word of exactly 127 rows has
squared Bell score strictly below `196/25` at the crossing. The first 53 rows
reach the odd tags. The 58 canonical suffixes reach accepting tag 10 and their
exchanges reach rejecting tag 9. The same three-row context recurrence checks
all 79,866 frontier intervals, representing 1,124,228,248,725,441,154,014,209,934
accepted joins. The closed window overlaps 1,566 classes, representing
125,609,517,437,690,499,553,034,240 joins with 43 center rows each.

The replay sends those classes to the signed verifier. It regenerates the
direct and rebased comparisons against the admitted profile `E`, which
exclude 29 suffixes. The remaining classes use the admitted matched guide
with root entry `32`, loop tag 8 and ending tag 10. The verifier checks a
terminal-ratio straddle over the closed strength bracket and adds the
weighted finite-guide transfer to each score interval. Backward ratio and
forward transverse intersections can exclude an inlet. Otherwise, backward
elimination of the ratio difference at the common terminal ratio gives an
upper bound on the score difference. At each split, prepending one row
partitions the remaining joins and the verifier checks their multiplicities.

The resulting tree has 191 nodes with 54 splits, 126 strict score leaves
and 11 inlet-ratio leaves. The weakest score upper including the transfer is
`-61736496790756490789709490170565743999655086 / 10^160`. A second backward
secant gives `-61875022956668077616183955603621420242873468 / 10^160` at the
same leaf. The total residual is zero.

Generate the same three reports as above and run from the repository root.

```sh
python3 -IBS "$signed/depth-119/replay.py" --depth 127 three-pair.json tight-gap.json adaptive.json > depth-127.json
printf '%s\n' '9c1427da5702ae6f3a4e4d14c2077d476db56900ee0be74c48e5927959e67a5e  depth-127.json' | sha256sum -c
```

The three generated reports use the existing [input pins](inputs.json).
The verifier also checks the SHA-256 of each source below before use.

| Input | Provenance | SHA-256 |
| --- | --- | --- |
| [Finite-100 report](../depth-110-capacity/input/inputs/finite-100-3795.json) | Landed `#3795` receipt already used by the depth-110 capacity verifier | `c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09` |
| [R544 secant supplier](depth127-inputs/r544-secant.py) | Original `portable-L-tail-proof-audit/independent.py` bytes | `8a43dc3181e6acef9aa0bef41b31829c3e6b545e5746746749edbdb189a71588` |
| [R552 receipt](depth127-inputs/r552-receipt.json) | Original `depth127-evidence.json` bytes used by the R556 replay | `34eb9da596b946d7d8eb213e3a06393075fdc2579aba3700c196f0acf7fe2f6f` |

The pre-port ratio-only replay fails at the first closed overlap.
The depth-127 replay requires the signed sweep to account for every
overlapping join before it emits a successful receipt.

## Depth 128

At the same full accepted fixed-strength tail crossing, the inclusive
localization excludes squared Bell scores at or above `196/25` for every
accepted native root-0 word of exactly 128 chronological rows. This uses
the fixed retention, matching and realization hypotheses above. The
54-row prefix ends in the even parity class. All 58 canonical suffixes
end at rejecting tag 14, and their side exchanges end at accepting tag 4.
Side-exchange equivariance gives the same ratio bounds for those physical
suffixes.

The shared recurrence separates all 81,432 class intervals from the
closed window. The minimum gap is
`10780518914628773218004154106586112529 / 2^128`. The exact census is
1,895,365,818,036,340,035,873,144,832 joins above and
1,477,318,928,139,983,426,169,484,970 below, with zero overlaps.
It includes all 58 suffixes, including the 29 already excluded by
negative signed bounds against profile `E`.

The counts agree per physical suffix with the R555 context replay and
in total with its independent center-count certificate. The R556 review
also checked the exact window, parity, signed margins and matcher endpoint
separation. The tracked receipt keys the suffix counts by canonical
orientation, with the physical census at tag 4.

Use the three generated reports from the replay instructions above.

```sh
set -o pipefail
python3 -EBS "$signed/depth-119/replay.py" --depth 128 three-pair.json tight-gap.json adaptive.json \
  | cmp - "$signed/depth-119/depth-128.json"
```

The expected SHA-256 is
`baf563f505ee754a4fc2fed0d326f9b7fabcb33f7c9befcc2d32f187d0ba0874`.
[Exact depth-128 replay receipt](depth-128.json)

## Depth 129

Use the fixed Pell seed, native physical root 0, a common retention for each
word, and the same inclusive localization at the full accepted depth-tail
crossing. A depth-129 word has 55 rows before one of the 58 surviving
length-74 suffixes. The cut tags are odd. The canonical orientation ends at
accepting tag 10, and the exchanged orientation ends at rejecting tag 9.

The shared solver verifies exactly 10,118,054,238,528,970,386,127,889,406
physical joins in 82,998 terminal interval classes. All classes are disjoint
from the closed ratio window needed for a tie or excess. Thus every accepted
root-0 word of depth 129 has squared score strictly below 196/25 at the
crossing.

~~~sh
python3 -IBS "$signed/depth-119/replay.py" --depth 129 three-pair.json tight-gap.json adaptive.json > depth-129.json
printf '%s\n' '1db13e7a931febb4c9cb2e3d066c5b28b0df1a2aa3301441b6cb9754d7ccd35a  depth-129.json' | sha256sum -c
~~~

Use the three reports pinned in [inputs.json](inputs.json). The committed
[depth-129 receipt](depth-129.json) records the rooted parity, the exact
strength bracket and the positive minimum separation from the closed window.

## Depth 131

Apply the same fixed Pell seed, root 0, shared retention and inclusive
terminal-ratio localization. Fifty-seven prefix rows give odd cut tags.
The canonical suffixes end at accepting tag 10. Their row exchanges end at
rejecting tag 9. All 86,130 terminal interval classes are disjoint from the
closed necessary window for a tie or excess. The smallest witnessed gap
is 13759477202624784864710017726917336411 over 2^128.

~~~sh
python3 -IBS "$signed/depth-119/replay.py" --depth 131 three-pair.json tight-gap.json adaptive.json > depth-131.json
printf '%s\n' '2070d0e4b983a239a45fe9b0adecd1c44903789e76b6446089024f44bf91865f  depth-131.json' | sha256sum -c
~~~

Use the reports fixed in [inputs.json](inputs.json). The committed
[exact receipt](depth-131.json) counts 58 × 3^57 physical joins.

## Depth 132

The even root-0 calculation excludes equality and strict excess at the same
accepted tail crossing. All 87,696 terminal interval classes are separated
from the closed window. A separate center-count bound covers every rooted
row word. Follow the [depth 132 statement and replay](depth-132.md) and compare
against the [exact receipt](depth-132.json).
