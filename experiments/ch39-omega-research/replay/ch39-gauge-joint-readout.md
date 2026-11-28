# Resolving spectra by their crossing scale and fitted strong coupling

For the fourteen fixed spectra, let $(L_n,a_n)$ denote the log scale and fitted low-energy strong coupling of the same three-way crossing in the [joint electroweak box](ch39-gauge-ew-box.md). Each prediction uses the same $(e,s)$ as the other spectra. Out of the 91 unordered spectrum pairs, 85 have disjoint joint prediction enclosures for every common input. Thus at most three spectra could give the same pair $(L,a)$, and at least nine distinct pairs occur at every common input. One set of nine spectra that are always distinguishable is $11661,11934,12207,12886,13291,19872,22027,48067,58214$.

| Readout | Pairs separated by its enclosures | Pairs with overlapping enclosures |
| --- | ---: | ---: |
| Fitted strong coupling | 80 | 11 |
| Log scale | 85 | 6 |
| Both at the same crossing | 85 | 6 |

The remaining pairs with overlapping joint enclosures are $(11661,28325)$, $(11934,12610)$, $(12207,12336)$, $(12207,13699)$, $(12336,13699)$ and $(48067,95478)$. A [synchronized difference flow](ch39-gauge-difference-flow.md) separates each of those six pairs at common inputs.

The [strong-coupling drift certificate](ch39-gauge-spectrum-multiplicity.md) removes the same electroweak dependence from every $a_n$. To compare the scales as well, subtract $q(e,s)=48.33(s-0.23129)-0.05375(e-127.930)$ from every $L_n$. The scale row of the same implicit two-equation solve gives $|\partial_s(L_n-q)|<0.14$ and $|\partial_e(L_n-q)|<0.00065$ across the box. The 80 accepted spectrum/cell combinations avoid all terminal sharp thresholds. The scale offset from its central interval is therefore bounded by $0.14(0.00004)+0.00065(0.03)=0.0000251$.

The two centered intervals per spectrum give an enclosing rectangle. Two predictions are separated as soon as either pair of intervals is disjoint. For the multiplicity bound, the intersection of any collection of closed axis-aligned rectangles contains the point whose coordinates are the maximum of their left and bottom endpoints, whenever the intersection is nonempty. Checking all pairs of those endpoint coordinates gives a maximum covering depth of three. Subtracting the common shifts preserves equality of predictions at common inputs.

Run `python3 ch39-gauge-joint-readout.py` with Python 3.12 and python-flint 0.9.0. [Joint interval replay](ch39-gauge-joint-readout.py)
