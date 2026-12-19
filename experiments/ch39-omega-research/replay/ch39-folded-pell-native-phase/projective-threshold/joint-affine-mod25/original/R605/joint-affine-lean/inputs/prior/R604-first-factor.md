# Exact modulo-25 ending graph for the first factor

For the fixed native Pell model of #8453, let \(X=(1-c)/2\), \(g=X^2+4X+1\), and \(G_{a,b}=X^2+(4+5a)X+1+5b\) for \(0\le a,b<5\). A collision here means a **nonempty signed matching word** whose integral comparison vanishes modulo \((25,G_{a,b})\). Rows are read chronologically. The graph decides, for any specified lift and literal ending, whether some rooted prefix gives a collision. It uses the accepted R603 recurrence and native frame classification. [Accepted R603 review](sources/r603/REVIEW.md) · [R602 proof](sources/r602/PROOF.md)

## Literal endings

Among the 18 length-three endings with a collision modulo \((5,g)\), exactly **132, 231, and 232** have none for any modulo-25 lift. The first two give the full arbitrary-prefix exclusions containing R603's 2132 and 1231, respectively.

At length four there are 46 modulo-5 endings. R603 excluded 1231 and 2132, which left 44. The new graph excludes eight more of those 44, namely **1132, 1232, 2231, 2232, 3131, 3132, 3231, and 3232**. The complete four-row residual is below. Each entry has a rooted collision in at least one lift. The ledger includes a shortest rooted collision for each entry, with lift, raw remainder, addresses, and terminal sign. [Full graph and witness ledger](runs/final/stdout)

| First row | Four-row endings with a modulo-25 collision |
| --- | --- |
| 1 | 1112, 1122, 1131, 1212, 1222, 1311, 1312, 1321, 1322, 1331, 1332 |
| 2 | 2112, 2122, 2131, 2212, 2222, 2311, 2312, 2321, 2322, 2331, 2332 |
| 3 | 3111, 3112, 3121, 3122, 3211, 3212, 3221, 3222, 3311, 3312, 3321, 3322, 3331, 3332 |

The unique globally shortest collision is **312**, with zero-based gate addresses \((8,8,2)\), terminal tag 2 and positive Bell sign. Its unique lift at that length is \(G_{4,1}=X^2+24X+6\). The raw block modulo this lift is \((9,9,15+10X,6,1)\). Substitution in \(H=10z-2u-12v-7(h+k)\) gives \(-25+100X\), which vanishes in the quotient. Two length-four collisions are 1131 and 2131 in \(G_{3,4}=X^2+19X+21\), with zero-based addresses \((0,9,8,11)\) and \((1,1,8,35)\). The shortest collision for the unshifted lift \((a,b)=(0,0)\) has length seven, with 1333332 as its lexicographically first witness. [Full shortest paths by lift](runs/final/stdout)

## Two-coordinate invariant

Write the raw block as \((u,v,z,h,k)\). R603's complete modulo-5 rooted graph has 627 vertices and 1,881 labeled edges. The checker compares its breadth-first reconstruction and each edge with the original R603 ledger. At all 626 vertices reached by nonempty words, \(u=v,\ h=k,\ z=0\) modulo \((5,g)\), and at least one of \(u,h\) is nonzero there. The seed lacks this symmetry, so the first row is evaluated in all five coordinates. The reduced field exists because \(g\) has no root in \(\mathbb F_5\). [R603 graph](sources/r603/runs/final/stdout) · [Checker](check.py)

In a fixed lift ring \(R=(\mathbb Z/25\mathbb Z)[X]/(G_{a,b})\), use the means \(p=(u+v)/2\) and \(q=(h+k)/2\). The half-differences \(d=(u-v)/2,\ e=(h-k)/2\), and \(z\) are in \(5R\) after every nonempty prefix. The pinches preserve that property because rows 1 and 2 interchange or mix the two coordinate pairs with the same coefficients, and row 3 mixes within each pair. After a pinch, write the resulting means and half-differences as \(\widetilde p,\widetilde q,\widetilde d,\widetilde e\) and the off-diagonal coefficient as \(\widetilde z\). Squaring gives
\[
p'=\widetilde p^2+\widetilde d^2+\widetilde z^2=\widetilde p^2,\qquad
q'=\widetilde q^2+\widetilde e^2=\widetilde q^2
\]
since \((5R)^2=0\). With \(\alpha=1-X\), the exact successor maps for rows 1, 2, and 3 are
\[
F_1(p,q)=F_2(p,q)=((\alpha p+Xq)^2,(Xp+\alpha q)^2),\qquad
F_3(p,q)=(p^2,q^2).
\]
The reader becomes \(H=10z+10d-14(p+q)=-14(p+q)\) in \(R\). Hence the modular test at a matching tag is \(p+q=0\).

At least one coordinate is a unit by the modulo-5 ledger and the criterion that an element of \(R\) is a unit exactly when its reduction in the field is nonzero. An inverse modulo 5 lifts by a single correction because \((5R)^2=0\). Normalize the pair by the inverse of \(p\) if \(p\) is a unit, and otherwise by the inverse of \(q\). The normalization is canonical under common unit scaling. Each successor is homogeneous of degree two, so scaling by a unit before a row scales its successor by the square of that unit. The normalized pair and native tag therefore determine all labeled successors and the zero test.

## Exhaustiveness and shortest witnesses

For each of the 25 lifts, start at a dedicated root with tag 0. Its outgoing edges use one full raw step, followed by the means and normalization. The other edges use \(F_1,F_2,F_3\) with the native tag updates. Breadth-first search gives 14,457 vertices including the 25 roots, and 43,371 labeled edges across the disjoint lift graphs. A vertex is accepting for the modular test exactly when it has tag in \(\{0,2,4,10\}\), is past the root, and its pair sums to zero. There are 23 such vertices across 16 lifts. The other nine lifts give an all-word exclusion.

Each vertex comes with a rooted word, and all successors of every vertex are present. Thus reachability in the graph is equivalent to reachability by rooted words. The checker also evaluates all three outgoing edges and the modular zero test on an unnormalized raw representative reached by the recorded word, using the archived five-coordinate convolution and monic division. Those checks agree with the pair calculation.

To decide a suffix, start with the accepting vertices in the chosen lift and take inverse images under its letters in reverse order. This yields exactly the possible graph states before the suffix, including the root when the suffix is a whole word. Every predecessor has a rooted witness because the graph was saturated from the root. An empty predecessor set proves exclusion for arbitrary rooted prefixes. Breadth-first distances give shortest prefixes, and traversing reverse edges of strictly decreasing distance gives all globally shortest collisions within each lift. The checker replays the raw comparisons and reconstructs native gate addresses for those words from the archived matrices. A separate forward walk over all 120 literal endings of length one through four reproduces the 59 surviving endings and their shortest witnesses. [Checker](check.py) · [Graph query](ending.py) · [Query replay](runs/suffix-query/stdout) · [Forward audit](runs/forward-audit/stdout)

## Algebraic transfer and residual

At a real tie the signed comparison vanishes at \(t=(1-c)/2\). If \(t\) is algebraic, its primitive minimal polynomial \(Q\) divides \(H_W\) in \(\mathbb Z[X]\). Any \(G_{a,b}\) dividing \(Q\bmod25\) forces a collision in its lift graph. A simple \(g\) factor of \(Q\bmod5\) supplies a unique lift by the accepted R603 argument. A repeated factor requires checking lift divisibility. The three-row exclusions apply whenever the word ends in one of those three-row strings and the lift hypothesis holds. [Accepted transfer](sources/r603/REVIEW.md)

The 36 four-row endings above remain modularly compatible, with the per-lift graph giving the exact residual at any length. Real ties in the surviving classes, repeated-factor cases without a lift, the arithmetic type of the global crossing, and finite attainment or strict overshoot at the crossing remain open here. The scope is \(X^2+4X+1\) in the fixed seed, reader, alphabet and shared-retention model.

## Replay and provenance

Run these commands from the directory containing this proof.

```sh
python3 -IBS check.py > graph.json
python3 -IBS ending.py 132 231 232 3131 312 1131 2131 < graph.json
```

The certificate tabulates lengths 1 through 8 in its stdout. The query accepts any nonempty literal ending. The finite graph and the proof have no suffix-length bound. Final and repeat runs have byte-identical stdout, empty stderr and exit 0. The accepted R603 replay from the input snapshot reproduces its original stdout and stderr exactly with exit 0. The original R602 and R603 streams and statuses are preserved byte-for-byte with source paths and SHA-256 digests. The full-state raw exploration stopped at exit 143 as its memory grew, and an intermediate inspection command with isolated Python imports exited 1 before the corrected inspection. Both preliminary runs are retained. Book validation is hosted CI only. [Source digests](sources/manifest.json) · [Final invocation](runs/final/argv.json) · [Final stdout](runs/final/stdout) · [Final stderr](runs/final/stderr) · [Final exit](runs/final/exit) · [Repeat](runs/repeat/stdout) · [R603 replay](runs/r603-replay/stdout)
