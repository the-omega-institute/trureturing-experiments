# Can a change of observation angle identify one and two updates on the same phase?

Fix the nonzero starting quaternion ray \([q]\). On six equal half-open intervals of a circle use the ordered pairs \((i,j),(i,k),(j,i),(j,k),(k,i),(k,j)\), in that order. At a phase \(x\) let \(A(x)\) be the first axis, and let \(B(x)\) be the terminal group element after the two left updates. Modulo sign, the product of distinct axes is the missing axis. The labels of \(A\) on the six cells are \((i,i,j,j,k,k)\), while those of \(B\) are \((k,j,k,i,j,i)\). Equality of the terminal rays is equivalent to equality of these labels, since right multiplication by \(q\) is injective on the four coordinate lines. [Strict native axis criteria](strict-native-axis.md) · [One- and two-step endpoint distributions](axis-endpoint-memory.md)

For Haar-uniform phase both outputs have the same marginal law. To compare them on the same input, measure the fraction on which
\[
 A(x)=\sigma\bigl(B(\varepsilon x+\theta)\bigr).
\]
Here \(\theta\) is a single shift in turns, \(\varepsilon=1\) or \(-1\) chooses a circle rotation or reflection, and \(\sigma\) is one fixed permutation of the three output labels. The largest possible Haar fraction is **one half**, attained even with the original labels and a rotation by one third of a turn. In comparison, arbitrary coupling of the two uniform marginal laws permits agreement on every trial. For instance, split each label fiber of \(A\) into its two cells, match them bijectively with the two cells of that label under \(B\), and map each matched pair by translation.

## Rigid clock changes and the choice of order

On each interval between adjacent multiples of \(1/6\) in \(\theta\), the Haar agreement is a linear interpolation of its two endpoint values. At an aligned rotation, the three equal pairs of adjacent \(A\)-labels are compared with three disjoint adjacent pairs from \(B\). Every adjacent pair of \(B\) has two different labels, including its last and first. Each pair contributes at most one match, even after relabeling or reversing the order. At the six aligned rotations with unchanged labels, the numbers of matching cells are \(0,2,3,2,3,2\).

Changing the cyclic ordering of the six allowed axis pairs changes this result. For example, use \((i,j),(i,k),(j,i),(k,j),(j,k),(k,i)\). With this ordering the second output at \(x+1/2\) equals the first at \(x\) for every phase, including the half-open boundaries. Counting the 120 cyclic orders while keeping all axis names fixed gives the following results. For reflected clocks the comparison in this count is up to a set of zero Haar measure.

| Allowed clock and label choices | Cyclic orders permitting full Haar agreement |
|---|---:|
| Rotation, original labels | 20 |
| Reflection, original labels | 24 |
| Rotation, any fixed relabeling | 32 |
| Reflection, any fixed relabeling | 32 |

The same 32 orders permit full agreement under some choice when both rotation and reflection are allowed. To enumerate them, fix the first pair at \((i,j)\), permute the five remaining pairs, and test whether the two six-letter patterns match under a cyclic or anticyclic index shift and the allowed label permutation. Full Haar agreement at an unaligned angle forces full agreement at its adjacent aligned angles by the linear interpolation. Thus the finite test exhausts the continuous angle parameter. These alternative orderings prescribe different phase-to-gate maps.

## Finite positive-ordinate sampling

Return to the lexicographic order. Put \(x_n=\{\gamma_n\log(2)/(2\pi)\}\) at the first 384 positive zeta ordinates. Keep the first observation at \(x_n\) and transform only the phase of the second. The exact best number of matched trials is **220 out of 384**, for either orientation, with or without label permutations. For a rotation with the original labels, \(\theta=22095/32768\) turns achieves this number. For a reflection with the original labels, \(\theta=1691/2048\) also achieves it.

For each orientation the [Arb and integer certificate](rigid-endpoint-angles.py) orders all 2,304 breakpoints \(j/6-\varepsilon x_n\) modulo one. It encloses each in a disjoint bracket of width \(1/(6\cdot 2^{64})\), separated from zero, and checks a complete-turn sweep against the initial cell counts. As the free shift increases, a point at a crossing enters the right-hand cell, for either sign of \(\varepsilon\). Thus every boundary value is attained in the region just after it. At each dyadic witness the certificate independently evaluates all 384 phases. The enumeration compares a single common clock change with a common fixed label permutation over the complete sample.

For comparison, if the two finite empirical distributions are fixed at their zero-offset readings and their occurrences can be paired arbitrarily, one can match 379 of the 384 trials. The one-step counts are \((118,148,118)\) and the two-step counts are \((120,143,121)\), so the sum of the coordinatewise minima is 379. Permitting a rigid clock change on the same 384 seeds defines a different constraint and may change the second empirical marginal. [Finite-prefix counts](axis-endpoint-memory.md)
