# Independent review of the second quadratic factor in #8453

**Approve the R603 modular claims.** Let \(g=X^2+4X+2\) and \(X=(1-c)/2\). Every nonempty signed matching word whose comparison vanishes modulo \((5,g)\) has the form \(P31\) or \(P32\), with \(P\in\{1,2\}^{*}\). The shortest nonvacuous suffixes that exclude all 25 lifts are `11`, `12`, `21` and `22`. Among left extensions of `231` and `132` the shortest exclusions are `3231` and `3132`, respectively. The 11 compatible lifts and all their residual classes agree with R603. [R603 proof](sources/r603/PROOF.md) · [Independent output](runs/final-audit/stdout)

## Native acceptance and comparison

Use the fixed native gate order, seed \(w=(2,1,1,-2)^\mathsf{T}\), Bell reader and shared real \(c\in[0,1]\). The checker starts with the doubled identity frame \(F=2I\), multiplies on the left by each addressed doubled gate \(G\), and stores \(GF/2\). It checks integrality and scaled orthogonality throughout. The closure has 576 frames and 36,864 addressed edges. Pulling back the diagonal projection on each of the five basis elements of the moving block gives three forms. Row 1 mixes \((u,h)\) and \((v,k)\), row 2 mixes \((u,k)\) and \((v,h)\), and row 3 mixes \((u,v)\) and \((h,k)\). Each pair \((a,b)\) becomes \(((1-X)a+Xb,Xa+(1-X)b)\). Rows 1 and 2 multiply \(z\) by \(1-2X\), and row 3 preserves it. This verifies the pinch for all shared retentions by linear interpolation between the identity and the diagonal projection. [Pinned matrices](sources/r603/inputs/audit/inputs/r599/frame-model.json) · [Independent reconstruction](review.py)

The seed becomes \((u,v,z,h,k)=(4,1,2,0,0)\) up to positive scale. Squaring the pinched block sends its coordinates to \((u^2+z^2,v^2+z^2,z(u+v),h^2,k^2)\). The real pinch and square preserve positive semidefiniteness and positive trace \(T=u+v+h+k\). The coordinates \(2z,u-v+h-k,u-v-h+k,u+v-h-k\) start nonnegative. The pinch retains some of these coordinates and multiplies the others by \(c\). Their square formulas use only sums of products of these nonnegative coordinates and \(T\). Each coordinate is bounded by \(T\) by positive semidefiniteness, so the normalized coordinates lie in \([0,1]^4\). The checker bounds \(|S|\) by 2 for every nonmatching reader using its coefficients on this cube. A matching frame has signed numerator \(L=2u-2v+4z\ge0\) after removing the reader sign. Its squared tie at \(196/25\) is equivalent to \(5L-14T=2H_W=0\), where \(H_W=10z-2u-12v-7(h+k)\in\mathbb Z[X]\). [Native reduction](sources/r603/inputs/suffix/inputs/r599/r597-primitive.md)

Starting at the singleton identity, follow all edges whose destination has the specified row. All 72 transitions and all acceptance bits of the 24 reachable frame subsets agree with the archived 16 tags. The matching tags are \(0,2,4,10\). The raw readout for `133` vanishes modulo \((5,g)\), but tag 9 has no matching frame. The word `31` reaches accepted tag 0 and has remainder \(3\). The \(P31\)/\(P32\) shape is a necessary condition for a matching zero. [Tag table](sources/r603/inputs/suffix/inputs/r599/native.py) · [Verified examples](runs/final-audit/stdout)

## Exhaustive quotient calculations

The C++ checker generates every state from the seed with the verified tags. It multiplies coefficient pairs by integer convolution and eliminates the degree-two term using the monic divisor. There are 315 raw tagged states modulo \((5,g)\). Keeping the last two rows and the number of row-3 entries capped at two gives 739 states and 2,217 outgoing edges. There are five matching zero classes. The seed is one, and the other four are represented by `1131`, `2131`, `11132` and `21232` at tags \(4,0,10,2\). Each of those four classes has exactly one row 3 and ends in `31` or `32`. The closure contains the seed and every successor, so every word has the comparison and annotations of its reached state. The root's zero is the empty word's score \(196/25\). [Closure checker](closure.cpp) · [Raw closure output](runs/closure-repeat/stdout)

For a literal suffix, start from all 315 raw tagged states and append the suffix. This examines arbitrary rooted prepends. The check reproduces the R603 counts for all 363 suffixes of lengths one through five and the R602 readout histograms for `31231` and `32132`. Every lifted quotient reduces to \((5,g)\), so a nonzero remainder in this table excludes every lift.

| Suffix | Eligible inlets | Zero inlets modulo \((5,g)\) |
|---|---:|---:|
| `11` | 127 | 0 |
| `12` | 101 | 0 |
| `21` | 105 | 0 |
| `22` | 123 | 0 |
| `3231` | 107 | 0 |
| `3132` | 103 | 0 |

Suffix `3` is vacuous because its eligible count is zero. The words below are explicit counterexamples to all-lift exclusion for the other one-row suffixes, for the two terminal triples, and for their other one-row extensions. Each has a zero in the quotient by \(G_{u,v}=X^2+(4+5u)X+2+5v\) modulo 25. The addresses are chronological and zero-based. The zeros were also verified by directly conjugating the laboratory matrix, pinching, squaring and applying the actual signed reader.

| Suffix | Word | \((u,v)\) | Tag | Addresses |
|---|---|---|---:|---|
| `1` | `111131` | \((3,0)\) | 4 | `0,0,9,9,8,35` |
| `2`, `132`, `1132` | `11132` | \((3,3)\) | 10 | `0,0,0,1,32` |
| `231`, `1231` | `111231` | \((3,0)\) | 4 | `0,0,0,8,1,32` |
| `2231` | `112231` | \((3,0)\) | 4 | `0,0,1,0,1,8` |
| `2132` | `1112132` | \((0,3)\) | 10 | `0,0,0,8,8,1,32` |

For each \(G_{u,v}\), close the seed under rows 1 and 2 with raw residues, tag and the last two rows of \(P\). This gives 32,455 states and 64,910 side edges per lift. Test both terminal pairs at every state. The results agree with R603 on every eligible group count, residual class and shortest group witness. All 55 shortest group witnesses were checked in the moving block by integer polynomial convolution and monic division, and in the laboratory by full matrix arithmetic. Both the independently found addresses and the archived addresses were checked. Breadth-first order gives shortest words with lexicographic ties.

| Lift digits | Shortest word | Tag |
|---|---|---:|
| \((0,0)\) | `1111111111132` | 10 |
| \((0,3)\) | `1111132` | 10 |
| \((0,4)\) | `1111111131` | 4 |
| \((1,1)\) | `11111131` | 4 |
| \((2,0)\) | `111111111111132` | 10 |
| \((2,1)\) | `111111132` | 10 |
| \((2,3)\) | `11111111111131` | 4 |
| \((3,0)\) | `111131` | 4 |
| \((3,2)\) | `11111111132` | 10 |
| \((3,3)\) | `11132` | 10 |
| \((4,2)\) | `111111111131` | 4 |

The other 14 lifts exclude every nonempty matching word. Each compatible lift has 2,509 zero class-and-terminal-row pairs, for 27,599 across all lifts. For a word of the required shape, run \(P\) to its tagged quotient class and look up the class for the chosen terminal pair. The ledger stores \(a+bX\) as \(a+25b\) on each `zero` record, together with the suffix, terminal tag, inlet tag and trailing rows of \(P\). This preserves the modular residual for every length. [Residual ledger](runs/closure-repeat/stdout) · [Witness report](runs/final-audit/stdout)

## Algebraic hypotheses and counterexamples

At an algebraic \(t=(1-c)/2\), let \(Q\) be its primitive integer minimal polynomial. Evaluation at \(t\) has kernel \((Q)\) in \(\mathbb Z[X]\) by rational minimality and Gauss's lemma. Hence \(Q\mid H_W\) at a matching tie. A factor of \(Q\) modulo 5 or a specified monic lift dividing \(Q\) modulo 25 must therefore divide \(H_W\) in the corresponding polynomial ring.

For a simple factor \(g\) of \(Q\bmod5\), write \(Q=gK+5E\) with integral polynomials. The class of \(K\) in \(\mathbb F_5[X]/(g)\) is invertible, since \(g\) has no root in \(\mathbb F_5\) and does not divide \(K\bmod5\). The unique linear remainder \(J\) representing \(EK^{-1}\) gives \(Q=5(E-JK)=0\) in the quotient modulo 25 by \(g+5J\). The check verifies this at the primitive nonmonic irreducible example \(10X^3+X^2+4X-3\), whose reduction modulo 7 has no root and whose evaluation changes sign on \((0,1/2)\). Its unique lift has digits \((3,0)\). For a repeated \(g\), the modulo-5 classification still applies and a modulo-25 application requires actual divisibility by a lift. The primitive irreducible example \(g^2-5\) has a physical root and no monic lift. In \(\mathbb Q(\sqrt5)\), the discriminant \(8+4\sqrt5\) of \(g-\sqrt5\) has norm \(-16\), so this quadratic is irreducible there and its root has degree four over \(\mathbb Q\). In every lifted quotient \(g=-5J\), so \(g^2-5=-5\). [Exact lift tests](runs/final-audit/stdout)

Both the primitivity and minimality requirements have actual real counterexamples if dropped. At \(c=1\), addresses \((0,10)\) give row word `11` and score \(14/5\). The true minimal polynomial is \(X\). The primitive reducible relation \(X(X^2+4X+7)\) has a simple \(g\) modulo 5 and the excluded monic factor \(X^2+4X+7\) modulo 25. The primitive relation \(Xg^2\) supplies a repeated-factor false implication. The imprimitive relation \(25X\), irreducible over \(\mathbb Q\), reduces to zero modulo 25. The actual comparison modulo the excluded lift is \(22+23X\). An interior test gives addressed word \((2)\) and score \(14/5\) at \(c=163/187\). Its minimal polynomial \(187X-12\) has nonzero remainder modulo \((5,g)\). Multiplying it by \(g\) gives a primitive reducible relation with the quadratic factor, and multiplying it by 5 or 25 gives the imprimitive variants. [Exact rational matrix computations](runs/final-audit/stdout)

Real attainment on the compatible lifts, the global crossing's arithmetic type, finite attainment there and strict finite overshoot remain open.

## Reproduction and receipts

Run from this review directory.

```sh
g++ -std=c++20 -O2 -Wall -Wextra -Werror -pedantic closure.cpp -o closure
python3 -IBS review.py --tags > tags.txt
./closure < tags.txt > closure.txt
python3 -IBS review.py closure.txt
```

The source manifest includes original paths, byte counts and SHA-256 digests. Byte-preserved R603 receipts include the successful packed and coefficient-pair runs, with identical stdout and stderr and exit 0, and the initial failed run with exit 1. The R602 original has exit 0 and empty stderr. The independent build, tag extraction, closure and final comparison have exit 0. The repeated tag, closure and final comparison streams agree byte-for-byte. Two early comparison runs failed at a tuple/list mismatch and a suffix-map initializer. Their scripts and original streams are retained alongside the corrected run. The review used standalone integer and rational checks. Book validation uses hosted CI. [Source digests](source-manifest.json) · [R603 original runs](sources/r603/runs) · [R602 original run](sources/r602/runs/final) · [Independent receipts](runs)
