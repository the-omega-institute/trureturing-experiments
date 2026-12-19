# R602 review of the four-row modulo-25 exclusion

**Approve for arbitrary rooted prefixes and every lift of their raw inlets.** In the fixed native Pell model, a signed matching word ending in chronological rows \(1231\) or \(2132\) has nonzero comparison modulo 25 in all 25 quotients by \(G_{a,b}=X^2+(4+5a)X+1+5b\), where \(X=(1-c)/2\) and \(0\le a,b<5\). Write \(g=X^2+4X+1\). [R602 proof](inputs/r602/PROOF.md)

## Saturation and lift certificate

The five raw coordinates \((u,v,z,h,k)\) start at \((4,1,2,0,0)\). Each row mixes its two diagonal pairs and then squares the block. The signed matching comparison is \(H_W=10z-2u-12v-7(h+k)\). The checker derives the row projections and matching reader signatures from the 64 archived gate matrices. It checks 576 frames, 36,864 addressed edges, and the 72 labeled edges of the 24 reachable frame subsets against their 16 native tags. For \(1231\) the permitted terminal tags are \(0,4\) and for \(2132\) they are \(2,10\). [Gate matrices](inputs/frame-model.json) · [Native tag source](inputs/native.py) · [Signed comparison](inputs/r597-primitive.md)

Modulo \((5,g)\), the graph starts at the raw seed with tag 0. All 627 vertices have rooted prefix witnesses and all 1,881 labeled successors stay in the graph. Thus it is exactly the reachable closure, by induction in each direction. The graph keeps the raw tuple with its tag throughout. Appending the suffix gives the following counts. [Full graph and zero-inlet ledger](runs/final/stdout) · [Original R602 ledger](inputs/r602/final/stdout)

| Suffix | Eligible tagged inlets | Zero tagged inlets modulo \((5,g)\) | Distinct zero raw tuples | Nonzero modulo-25 remainder counts by raw tuple |
| --- | ---: | ---: | ---: | --- |
| \(1231\) | 200 | 13 | 7 | \((0,20)\) × 3, \((5,0)\) × 2, \((20,5)\) × 2 |
| \(2132\) | 202 | 12 | 6 | \((0,20)\) × 2, \((5,0)\) × 2, \((20,5)\) × 2 |

Write the ten scalar inlet coefficients in the basis \(1,X\) as their canonical digits plus \(5e\). The two coefficients of \(g\) receive increments \(5a,5b\). The suffix computation and monic remainder give two integer polynomials in these twelve inputs. Every Taylor term of degree at least two in the increments contains \(25\). The remainder modulo 25 therefore equals the base remainder plus five times the sum of the twelve first-order columns weighted by their digits modulo 5. On every zero tuple, all twelve columns vanish. The checker forms the full four-row polynomial by integer convolution and uses monic long division to recover the columns by single-digit differences. It checks all 25 quadratic lifts at the base tuple and at each of the ten individual inlet perturbations. Each tuple, tag, prefix witness, column, and base remainder agrees with R602. Every other eligible inlet has nonzero reduction modulo \((5,g)\) for every lift. [Independent checker](check.py) · [Replay](runs/final/stdout)

An unrooted raw inlet can vanish. In the quotient modulo \((25,g)\), take tag 4 and inlet pairs \((22,2),(3,23),(1,3),(4,23),(21,2)\). The first pinch in \(1231\) gives \((1,-1,7,0,0)\), whose block square is zero since \(7^2=-1\) modulo 25. The terminal tag is 4 and the inlet reduction is outside the rooted closure. [Verified counterexample](runs/final/stdout)

## Algebraic transfer

At a real tie the positive trace and the signed reader identity give \(H_W(t)=0\) for \(t=(1-c)/2\). For algebraic \(t\), let \(Q\) be its primitive integer minimal polynomial. The rational evaluation kernel and Gauss’s lemma give \(Q\mid H_W\) in \(\mathbb Z[X]\). This divisibility holds for a nonmonic \(Q\) as well. Any monic \(G_{a,b}\) dividing \(Q\bmod25\) would force the comparison to vanish in the same quotient, contrary to the certificate. [Exact signed comparison and kernel](inputs/r597-primitive.md)

Suppose \(\bar g\) is a simple factor of \(\bar Q\) in \(\mathbb F_5[X]\). Take an integer lift \(K\) of \(\bar Q/\bar g\) and write \(Q=gK+5E\). As \(\bar g\) is irreducible and \(\bar g\nmid\bar K\), \(K\) is invertible modulo \((5,g)\). There is a unique linear \(J\) over \(\mathbb F_5\) with \(JK=E\) there. In the quotient modulo \((25,g+5J)\), \(Q=5(E-JK)=0\). This proves the required one-step Hensel lift for any leading coefficient of \(Q\). A repeated \(\bar g\) requires checking the explicit lifted-factor condition. For example, \(g^2-5\) has no such lift and \(g^2\) has all 25. [Verified lift examples](runs/final/stdout)

A primitive relation \(R\) vanishing at \(t\) factors as \(R=QS\). Its modular factor is usable if it can be assigned to \(Q\), for example when the reduction of \(S\) is coprime to \(\bar g\). In that case \(S\) is a unit modulo \((25,G_{a,b})\), since an inverse modulo 5 improves to an inverse modulo 25 by one correction. A simple factor of \(R\bmod5\) alone gives no such assignment. At \(c=1\), \(t=0\), the addressed matching word \(111231\) ties because the pinches are identities and squaring scales the seed block by a positive scalar. The primitive relation \(Xg\) contains \(g\) as a simple factor modulo 5 and as a monic factor modulo 25. Its minimal factor is \(X\). [Real and modular counterexample](runs/final/stdout)

The verdict covers the four-row theorem. The global crossing’s arithmetic type, finite attainment, and strict finite overshoot remain open.

Run `python3 -IBS check.py` in this directory. The source manifest preserves original paths, byte counts, and SHA-256 digests. The final replay and its repeat have byte-identical stdout, empty stderr, and exit 0. [Source manifest](inputs/manifest.json) · [Command](runs/final/argv.json) · [Stdout](runs/final/stdout) · [Stderr](runs/final/stderr) · [Exit](runs/final/exit) · [Repeat](runs/repeat/stdout)
