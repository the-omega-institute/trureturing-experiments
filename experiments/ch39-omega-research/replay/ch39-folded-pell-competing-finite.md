# Two competing finite Pell witnesses at a common strength

Use the definite-sheet Pell seed, the 64 native addresses and the fixed Bell
readout. The exact strength is $\eta=0.187101096662162$ and every row of each
word uses the same retention $c=1-\eta=0.812898903337838$. The word is read
chronologically from left to right.

| Retained rows | Depth | Outward enclosure of $10^{21}(L^2-196/25)$ | Strict lower bound on $L^2-196/25$ |
| --- | ---: | ---: | ---: |
| $3^{5960353}\,1^{11199880}\,312312132132$ | 17,160,245 | $[2903819,2908378]$ | $2.90\times10^{-15}$ |
| $3^{30167}\,1^{56687}\,2312312132132$ | 86,867 | $[1311610,1318262]$ | $1.31\times10^{-15}$ |

The tags after the row-3 run, the row-1 run and the tail are $(9,9,10)$
and $(9,4,10)$, respectively. The replay computes transition powers on the
canonical native automaton. Its positive Bell pullback at tag 10 realizes
the positive arm sum $L$ for each full word, so each strict squared excess
gives a score above $14/5$. [Native language and pullback](ch39-folded-pell-native-language.md)

The witnesses share the ending 12312132132. The two preceding rows are
13 and 23, respectively, whereas the older finite witness has 11.
Each fixed word stays above $14/5$ in a right neighborhood by continuity
at the common strength. This raises the strict lower bound on the
strict-excess strength supremum from $0.1871010966621$ to
$0.187101096662162$, a difference of $6.2\times 10^{-14}$. The exact
supremum and finite attainment there remain open. [Earlier finite witnesses](ch39-folded-pell-finite-excess.md)

## Accounting for the whole word

After the $n$ row-3 symbols, $R=(3/4)c^n$ exactly and $t=h=0$.
The radial enclosure uses the bound on the last 1,000 row-3 inputs in
the existing compression proof. For the row-1 run, the replay encloses
the first $m-250$ steps using the zero-ratio transverse contraction and
the summed log increments. It checks that the physical ratio stays
below $10^{-10}$ through the cut, then encloses the cut state with
outward bounds. The replay verifies both enclosing inequalities at
the ends of the search bracket by outward log comparisons.
[Contraction, cutoff and recurrence](ch39-folded-pell-finite-excess.md)

| Compressed row-3 prefix | Compressed row-1 prefix | Direct row-1 suffix | Direct tail |
| ---: | ---: | ---: | ---: |
| 5,960,353 | 11,199,630 | 250 | 12 |
| 30,167 | 56,437 | 250 | 13 |

The remaining 262 and 263 symbols are applied one at a time with
rational outward interval arithmetic on the $10^{-48}$ grid.
The squared score and its strict lower bound are evaluated from the
terminal enclosure.

## Replay

From the repository root, run with Python 3 and its standard library.

~~~sh
set -o pipefail
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-competing-finite.py |
  diff -u experiments/ch39-omega-research/replay/ch39-folded-pell-competing-finite.json -
~~~

[Replay](ch39-folded-pell-competing-finite.py) ·
[Certificate](ch39-folded-pell-competing-finite.json)

## A crossing of the longer word

The 17,160,245-row word has squared-score excess above
$6.88\times10^{-20}$ at $\eta=0.1871010966621634849$ and below
$-8.35\times10^{-20}$ at $\eta=0.1871010966621634851$. Continuity gives
a crossing between these strengths and the strict global lower bound
$\eta_{\sup}>0.1871010966621634849$.

The replay uses the certified ratio and transverse enclosures at the
compressed cut. At each fixed strength, it evaluates the score at the
cut ratio midpoint and bounds the derivative with respect to the cut
ratio over the full enclosure. The interval mean value theorem then
covers every admissible ratio and transverse state. The terminal
replay uses the same 262 literal rows and native tag 10.

## A simple crossing of the shorter word

The 86,867-row word remains accepted at tag 10 throughout the strength
interval. For its squared-score excess, outward interval differentiation
from the native inlet encloses the strength derivative in
$[-1.94982,-1.94974]$ on $[0.187101096662162,0.1871010966621628]$.
Exact opposite endpoint signs give a unique simple right crossing in
$(0.1871010966621626,0.1871010966621628)$. This isolates a finite word's
crossing below the global critical strength. The directed replay shares
the native row and score functions with the rational certificate.

```bash
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-finite-crossing.py
```
