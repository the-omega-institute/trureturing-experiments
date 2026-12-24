# Structure theorems behind Chapter 39

Chapter 39 of *Geometric Intuition for Quantum Computing* starts from the comparison of points on the three-sphere and ends with small finite machines. Along the way it states numbers and laws for particular cases: ranks up to five, a grid of 64 faces, gates on a Klein bottle with quaternion labels. For twenty of these cases this directory answers the general question. What happens in every other case, and what decides it? Each note states a theorem with all definitions, gives a complete written proof, names earlier work and lists what a finite computation has checked. The program with the same name recomputes the finite cases. The notes for Chapter 38 are [next to this directory](../ch38-structure-theorems/README.md).

| Note | Section | Result in one sentence | Checks |
| --- | --- | --- | ---: |
| [Ranks of ternary comparison](ternary-comparison-rank-spectrum.md) | §39.4 | Connected noncommutative comparison structures have feature rank 5, 7 or any number from 9 on. Ranks 6 and 8 do not occur. | 80 |
| [Handed second-order law](handed-second-order-law-and-bracket-closure.md) | §39.5 | The second-order law on the three-sphere differs from its mirror image in the sign of one of four coefficients. Among real Lie algebras of dimension at least two, only $\mathfrak{su}(2)$ closes on $X$, $Y$, $[X,Y]$ in three dimensions for every independent pair. | 70 |
| [Rational Peter–Weyl theorem](rational-peter-weyl-three-sphere.md) | §39.7 | Over the rational numbers the block of integer spin $j$ is a full matrix algebra. The block of half-integer spin is a matrix algebra over the rational quaternions. | 111 |
| [Groups of the edge-sum subdivision](edge-sum-refinement-groups.md) | §39.9, §30.11 | The three corner steps generate a congruence subgroup of index 56 in $SL_3(\mathbb Z)$. They reach every matrix modulo $q$ exactly for odd $q$. | 116 |
| [Pairs of gates with the Klein-bottle relation](klein-bottle-gate-pairs.md) | §39.11 | For every finite group the marked gate pairs correspond, after one free choice, to commuting pairs. This gives closed counts of pairs, lifts and conjugacy classes. | 323 |
| [Holonomy of octant-tiled surfaces](octant-tiled-surface-holonomy.md) | §39.11 | Among surfaces with six triangles at every vertex the holonomy group is $S_4$ exactly for the grid Klein bottles $K_{p,q}$ with 3 not dividing $p$. | 72 |
| [Laws that look the same at every scale](exact-block-scale-laws.md) | §39.16, §38.48 | A set-sum rule agrees with its $b$-fold refinement for one $b\ge2$, equivalently for all $b$, exactly when its neighbourhood is empty or a box. | 103 |
| [How far a cell must see](coarse-update-voxel-radius.md) | §39.16, §38.49 | In a cube of $2^d$ blocks of odd side $n$, a cell rule can reproduce the update of whole blocks exactly when each cell sees up to distance $(d+2)(n-1)/2+1$. For even $n$ a small correction appears, given for $d\le9$ and $d=12$. | 49 |
| [Towers of nested tiles](nested-tile-towers.md) | §39.16 | A tower without end is a free sequence of tile bodies plus one remembered corner per layer. For the 64-bit tiles of the book, 63 bits are fixed by two bodies and the last bit says whether the tile two layers down is full. | 79 |
| [Groups of a reversible Feistel cell](feistel-cell-groups.md) | §39.20, §38.53 | With freely chosen gate words the cell reaches exactly the affine permutations if the number of axes is odd and NAND is not used, and exactly the even permutations if NAND is allowed. | 101 |
| [Two learning gates and the groups they generate](learning-gates-and-shift-coupled-groups.md) | §39.18, §39.20, §38.53, §38.55 | Exactly two reversible gates correct a stored bit with one bath bit, one of order 3 and one of order 2. With a wave that couples neighbouring axes the order-3 gate generates a group that is given for every odd number of axes. | 105 |
| [Groups with exactly one zero partner](unique-zero-partner-groups.md) | §39.1 | A group has an invariant comparison in which every point has exactly one partner with reading 0 exactly when its centre contains an element of order 2. For compact Lie groups the least feature rank is computed, 5 for $SU(2)$ and 17 for $SO(4)$. | 107 |
| [Tests that always accept one pure state](certain-acceptance-and-copy-counts.md) | §38.9 | A test on $K$ copies that surely accepts $v$ accepts $u$ with probability at least $\lvert\langle u,v\rangle\rvert^{2K}$. The Fabry–Pérot profile of the section belongs to no test on a fixed number of copies, but to one with a random number. | 56 |
| [When two faces of the edge-sum subdivision are congruent](edge-sum-face-congruences.md) | §39.9, §38.35 | Congruences between faces are rational orthogonal matrices of odd denominator. Up to depth 7 the congruence classes are the coordinate-permutation orbits, $(2^L+1)(2^L+2)/6$ of them. From depth 8 on there are fewer. | 102 |
| [Lie algebras in which $X$, $Y$, $[X,Y]$ close](bracket-closure-over-fields-and-generic-triples.md) | §39.5, §39.1 | Over every field of characteristic other than 3 these algebras form four explicit types. In a compact Lie algebra the largest closure error is 0 or half the squared maximal operator norm, never anything between. | 104 |
| [Round spheres inside comparison structures](round-sphere-patches-in-comparison-structures.md) | §39.4 | Points whose mutual readings are those of a small patch of a round sphere generate one of an explicit list of Clifford-algebra models. In feature rank at most 8 a patch of dimension at least 2 gives the unit quaternions, and 8 is sharp. | 53 |
| [Digit matrices without a rational fixed point](digit-matrices-without-rational-fixed-points.md) | §39.1, §38.1, §24.3 | Modulo 2 the two nonsingular 0/1 matrices without a rational fixed point are the elements of order 3. For digits $0,\dots,p-1$ irreducibility modulo $p$ is sufficient, and it is necessary only for $p=2$. | 100 |
| [Finite sets closed under complement and doubling](complement-doubling-closed-sets.md) | §39.6 | Exactly five finite sets of rational readings are closed under $s\mapsto1-s$ and $s\mapsto4s(1-s)$. The only one with three elements is $\lbrace 0,\frac12,1\rbrace $. | 52 |
| [Bell scores when every angle has bounded height](height-capped-bell-angles.md) | §39.12 | The CHSH staircase of Pell quotients is the same for a cap on the half-angle tangent and for a cap on the denominators of cosine and sine. With three settings per side the staircase no longer follows the continued fraction of the ideal tangent. | 68 |
| [Towers that obey the same scale law at every level](scale-law-towers.md) | §39.16 | The law holds at every level and time exactly when the distances to the window cells equal the rounded block distances of the next finer level. The towers that satisfy it have about 48.26 bits of entropy per level, against 56 for all compatible towers. | 56 |

## Kinds of evidence

The theorems rest on the written proofs in the notes. The programs check finite cases and cannot replace a proof. Where a statement rests on a complete finite search, for example the list of 24 rules for windows of four cells in the plane, the note says so. Statements already checked by the Lean kernel are linked individually. Several ingredients are classical. Each note separates them from the rest and claims no priority.

## Running

Run from the repository root. The programs use only the Python standard library and read no files. They were run with Python 3.13.

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/ternary-comparison-rank-spectrum.py
```

To run all of them and stop at the first failure:

```sh
for f in experiments/quantum-geometry/ch39-structure-theorems/*.py; do python3 "$f" > /dev/null || { echo "$f failed"; break; }; done
```

Each program needs at most half a minute of processor time. It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check, ends with `<N> checks, <F> failures`, and exits with status 1 when a check fails.
