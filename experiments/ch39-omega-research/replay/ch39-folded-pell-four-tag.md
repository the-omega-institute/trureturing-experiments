# Four accepting Pell words at a common exact strength

The four R515 seat 0 witnesses for trureturing-books #8453 use the
normalized projector of $(2,1,1,-2)$, the 64 fixed J.5 controls,
the fixed Bell readout, and a single rational strength
$\eta=0.187101096662163531$. Every row uses the exact retention
$c=1-\eta=0.812898903337836469$. The words and their original labeled
address sequences are in [the fixed inputs](ch39-folded-pell-four-tag-inputs.json).

| Accepting tag | Tag before suffix | Rows | Signed excess $L-14/5$ | Squared excess $L^2-196/25$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 7 | 416 | [1243, 1244] | [6965, 6966] |
| 2 | 3 | 579 | [1631, 1632] | [9136, 9137] |
| 4 | 14 | 544 | [1719, 1720] | [9631, 9632] |
| 10 | 9 | 707 | [1478, 1479] | [8276, 8277] |

Both excess columns give closed outward intervals in units of $10^{-21}$.
The signed intervals come from direct propagation of the addressed
$4\times4$ matrices. Each fixed word has positive trace denominators
throughout its computation at this strength. Its score is consequently
continuous on a neighborhood of the given strength and stays strictly
above $14/5$ on some right neighborhood. In the model's admissible
strength range this implies $\eta_{\sup}>0.187101096662163531$.
The value of the supremum and finite attainment there remain open.

## Native addresses and interval arithmetic

The row words read chronologically as the input prefix followed by the
input suffix. Each zero-based address indexes the lexicographically
sorted pair of sign triples. A triple $(s_1,s_2,s_3)$ denotes the
quaternion $(1,s_1,s_2,s_3)/2$. The replay prints the index-to-sign
table and the doubled final frame for each witness.

The replay reconstructs the 576 frames and 36,864 transitions using the
native language helper. It checks that the 24 reachable endpoint subsets
map to the 16-state DFA. For the particular address at each row it composes
that address's gate with the current frame and verifies the retained row.
It checks the DFA tags at the cut and at the end. The final frame in each
address sequence belongs to the set with positive Bell pullback
$\Gamma^\top B\Gamma=B$.

The matrix calculation rotates the payload with the addressed gate,
scales its off-diagonal entries by $c$, squares it, and divides by the
trace. The common scaling from the doubled gate cancels upon trace
normalization. The replay uses integer endpoints on the $10^{-1024}$
grid. Products and quotients enclose the extrema of the endpoint
combinations by rounding the lower bound down and the upper bound up.
Every quotient checks that the trace interval has a positive lower
bound. The replay verifies $L>14/5$ before squaring. It also uses the
historical #3766 recurrence from the Pell seed $(R,s,t,h)=(3/4,0,0,0)$
with its $10^{-165}$ grid, and checks that both methods reproduce the
four R515 squared-excess intervals.

This is an exact computation for the fixed mathematical model. The
native addresses specify model controls and any laboratory use would
require validation of the corresponding preparation, instrument, and
readout. The scope is a source replay for review. Hosted publication is
a separate step.

## Replay

Run these commands from the experiments repository root with standard-library Python 3.11.

```bash
p=experiments/ch39-omega-research/replay
python3 -IBS "$p/ch39-folded-pell-four-tag.py"
python3 -IBS "$p/ch39-folded-pell-finite-excess.py" |
  diff -u "$p/ch39-folded-pell-finite-excess.json" -
```

The first command writes the new certificate to stdout. The second
checks the historical #3766 output byte for byte.
