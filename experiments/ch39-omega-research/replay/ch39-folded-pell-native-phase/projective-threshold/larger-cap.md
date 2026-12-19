# Exact exclusion through the doubled arithmetic caps

In the inherited closed retention band, no nonempty chronological word on the pinned 64-gate Pell alphabet has squared Bell score `196/25` at a rational retention with reduced denominator at most `8291514261140495303591832` or a real quadratic retention with primitive minimal-polynomial height at most `40000000000000000`. The height of `a x² + b x + d` is the maximum of the absolute values of its three coefficients. The result uses the seed, laboratory Bell reader, native gate order and one common real retention per word from the projective-threshold replay. It covers accepted histories on the same alphabet. The empty word ties throughout the band. The global crossing’s arithmetic class and attainment, equality beyond the caps and strict finite overshoot remain open. [Pinned model and closed band](larger-cap-inputs.json) · [Recurrence and divisibility](README.md)

## Enumeration

| Family | Enumerated through doubled cap | Survive constant and conjugate filters | Covered in smaller cap | New shell survivors |
| --- | ---: | ---: | ---: | ---: |
| Rational | 378 | 119 | 29 | 90 |
| Real quadratic | 1,342 | 364 | 37 | 327 |

The two inherited Farey parents have determinant one and enclose the band. Every reduced rational in the band is a combination of their numerator-denominator pairs with positive coprime integer coordinates. Its denominator is the same positive linear combination of the parent denominators, so bounding this sum gives an exhaustive search. For quadratics the inherited coefficient basis has determinant of absolute value one. The rounded linear transformation uses the band midpoint and width to bound the transformed constant via the equation at the root. Its inverse gives absolute lattice coordinate bounds of `(41, 28, 12)` at the larger height cap. The replay searches this entire box, retaining primitive positive leaders, positive nonsquare discriminants and a real band root. It compares the ordered polynomial lists and survivor lists to the independent exact enumeration. It also compares the lower-cap restrictions to the earlier replay row by row. [Earlier arithmetic filters](endpoint-length.md) · [Earlier capped exclusion](capped-exclusion.md) · [Enumeration fingerprints](larger-cap-inputs.json)

For a signed tie, the primitive polynomial \(M\) divides the corresponding integer signed readout \(F_\sigma=5\operatorname{tr}(BX_n)-14\sigma\operatorname{tr}(X_n)\). Each shell survivor requires a matching signed product at retention \(1\) and a degree drop by the terminal step. At \(1\), the part of \(M(1)\) coprime to \(10\) divides none of the nonmatching endpoint differences after their powers of \(2\) and \(5\) are removed. In the all-maximal-degree case, the 100-state leading quotient allows only the previously computed edge primes and terminal valuations. Every shell leader violates this condition. [Endpoint proof](endpoint-congruences.md) · [Leading coefficient proof](degree-drop.md)

## Shell witnesses

| Witness | Rational | Real quadratic | Total |
| --- | ---: | ---: | ---: |
| Prime residue graph | 61 | 249 | 310 |
| Squaring orbit at minus one | 24 | 73 | 97 |
| Prime-power residue graph | 4 | 3 | 7 |
| Residual proof | 1 | 2 | 3 |

A residue (hmod m) with (M(h)\equiv0) forces the signed readout to vanish at the same residue. The replay checks this root for each modular witness and searches every reachable state in the associated graph. Every transition combines the matrix in moving coordinates, the first-drop automaton and the subset of cumulative products compatible with the frame prefix. The graph checks the readout whenever the drop has occurred and the product subset contains a matching endpoint. At \(m=p^k\), a nonzero matrix vector has common \(p\)-power content (s=\gcd(m,v_1,\ldots,v_6)). A pivot of \(v/s\) prime to \(p\) has an inverse modulo \(m/s\). Multiplying \(v\) by this unit retains its content. The zero vector is retained, and the signed readout is homogeneous under unit scaling. The replay closes 95 selected prime graphs with 338,913 states and four selected prime-power graphs with 7,656 states. [Moving-frame proof](capped-exclusion.md) · [Selected witnesses and counts](larger-cap-certificate.json)

For the 97 minus-one witnesses, the inherited matrix identities reduce the matching-side readout to factors with roots \(-1,-6,(-6)^{-1}\) along the squaring orbit starting at \(4\). The replay proves the requisite primes and orders. The odd part of the order excludes \(-1\), and each record excludes the other two roots by the order test, a projected orbit or a completed orbit. [Minus-one identities](capped-exclusion.md) · [Arithmetic certificates](larger-cap-certificate.json)

### Three residual proofs

- Row 6 is \(4489779678692006871766215x-3649736977037236151068003\). At zero retention its constant is divisible by both \(2290493\) and \(11448060889\). The initial laboratory diagonal has two equal pairs with ratio \(16\), or two nonzero entries with ratio \(81\), up to scale and permutation. Monomial gates square the ratio. A dense gate produces a uniform diagonal from the total trace. The character certificates keep the ratios away from \(-1,-9/19,-19/9\), so the trace stays nonzero and both signed readouts are nonzero at zero retention. [Rational verifier](larger-cap-proofs/rational.py)
- Row 154 is \(25353309888005684x^2+12708569995392327x-27084367097218902\). At zero retention modulo \(3\), the initial diagonal is all ones or a singleton. A dense gate sends a singleton to all ones, and the all-ones signed readouts are nonzero. A singleton that persists requires a first ray with magnitudes \(0,0,2,6\) for the doubled gate and only monomial gates thereafter. At retention \(1\) the cumulative native ray has \(\ell^1\) norm \(4\) and squared norm \(10\). The signed readout after removing the factor \(160^{2^n-1}\) is an integer of absolute value between \(60\) and \(220\). It cannot be divisible by \(M(1)=10977512786179109\), which is coprime to \(160\). [Modulo-3 and endpoint verifier](larger-cap-proofs/quadratic_one.py)
- Row 291 is \(34549756707872232x^2+14840982594510168x-34894857571472947\). Its constant vanishes modulo \(351077\) and \(35531\). The zero-retention readout reduces to the same three forbidden ratios as for row 6. The first prime uses fourth-power membership for the two starting ratios. The second checks both complete squaring orbits. Either certificate excludes equality. The verifier also reproduces the independently read-back singular-root arithmetic for this polynomial. [Quadratic zero-retention verifier](larger-cap-proofs/quadratic_two.py)

The row numbers are zero-based in the ordered list of 417 shell survivors. The replay checks each residual verifier against the exact enumerated polynomial and compares its finite checks with the corresponding original receipt. [Residual receipts](larger-cap-residual-checks.json) · [Original evidence digests](larger-cap-inputs.json)

Run the existing entry point `python3 -IBS replay.py` from this directory. The standard-library replay verifies the smaller cap before deriving the doubled-cap shell from the same inputs.
