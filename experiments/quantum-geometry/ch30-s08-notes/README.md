# Notes behind Section 30.8

Section 30.8 of *Geometric Intuition for Quantum Computing* states several exact worst-case constants for readers of throat fidelities and of signed gate readings. Each note states the model and the result with all definitions, gives the written proof and lists what the program with the same name checks. None of this is a Lean verification.

| Note and program | Place in section 30.8.3 | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [Distortion of nested cells](nested-cell-distortion-by-depth.md) · [program](nested-cell-distortion-by-depth.py) | "How does the coordinate distortion grow", "Does the bound return after depth fifteen?" | The bound $\varphi^{2L}$ on the condition number of two columns holds at depth $L$ exactly for $L\in\lbrace0,\dots,14,16,17,18,20\rbrace$. | 32 |
| [Reader constant at depth three](depth-three-reader-constant.md) · [program](depth-three-reader-constant.py) | "The worst instrument error also depends" | The sharp inverse constant has one normalized optimum, is algebraic and lies between 69.41513230527513 and 69.41513230527515. | 17 |
| [Reader constant for large condition number](reader-constant-large-condition-number.md) · [program](reader-constant-large-condition-number.py) | "In deeper parent cells" | $C(K)=\frac{462722}{119625}K+\frac{1468626526080}{17075404030399}K^{-1}+O(K^{-3})$. | 8 |
| [Zero table and preturn menus](zero-table-menus.md) · [program](zero-table-menus.py) | "A finite table of actual zero ordinates" | Among 756 menus the largest reading error that still identifies one of twelve zeros with one corrupt pair is 0.02318143427…, and 0.02277449154… when heights may shift by 0.001. | 14 |
| [Height error in a closed window](closed-window-height-error.md) · [program](closed-window-height-error.py) | "The two menus lose accuracy in different ways", first half | Exact worst errors past the thresholds of three and four primes, and the jump of the small-noise amplification from 2.58500002… to 2.96365061…. | 12 |
| [Separated pairs near the threshold](separated-pair-threshold.md) · [program](separated-pair-threshold.py) | the same paragraph, second half | The least noise that confuses separated heights, its expansion to third order, the farthest pair above it and the bound $3\varepsilon$ below it. | 21 |
| [Signed reader with labels](signed-reader-total-variation.md) · [program](signed-reader-total-variation.py) | "A signed reader" | The two report laws have least total variation $9/1024$ at the biased weights, and $9\log11/(32\pi\sqrt{11}\log T)$ to leading order in the zero-clock model. | 13 |
| [Ordered-bin readers](ordered-bin-readers.md) · [program](ordered-bin-readers.py) | "Ordered bins for signed contrasts" | The best guarantee is $8/64$ for odd readers with at most five bins and $12/64$ for readers with six bins. | 15 |

`zero-table-menus.py`, `closed-window-height-error.py` and `separated-pair-threshold.py` need python-flint 0.9.0. The other programs use only the Python standard library. Each program stops with a nonzero exit status at the first failed check and otherwise ends with `PASS <number> checks`.

~~~sh
cd experiments/quantum-geometry/ch30-s08-notes
for f in *.py; do python -B "$f" | tail -n 1; done
~~~
