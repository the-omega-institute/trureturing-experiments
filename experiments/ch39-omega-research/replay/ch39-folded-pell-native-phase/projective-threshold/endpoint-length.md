# Word-length bounds for finite Pell Bell equality

Use the Pell seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the fixed laboratory Bell reader, and the 64 address-ordered native gates at trureturing commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. Apply one retention \(c\) at every gate of a nonempty chronological word, with address repetition allowed. The hit condition is \(S_g(c)^2=196/25\). The retention \(c\) lies in the closed interval \([L,U]\) below, shared by the R577 and R578 rooted receipts. The strength interval is \([1-U,1-L]\). [Model and signed polynomial](README.md) · [Band inputs and original references](endpoint-length-inputs.json)

```text
L = 25403090729307389495492689515641211355364348609789811428867817400712726748211/31250000000000000000000000000000000000000000000000000000000000000000000000000
U = 8128989033378364638557660645005187633716591555313029563006915400296807/10000000000000000000000000000000000000000000000000000000000000000000000
```

| Retention in the band | Inclusive cap | Candidates | Survivors of the constant-term and conjugate tests | Simple endpoint minimum | Double endpoint minimum | Necessary word length |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Reduced rational denominator | 4,145,757,130,570,247,651,795,916 | 95 | 29 | 498,239,397,201,043,227,488 | 1,723,908,314,315,609,567,142 | **498,239,397,201,043,227,488** |
| Primitive quadratic coefficient height | 20,000,000,000,000,000 | 170 | 37 | 15,779,803,339,318 | 8,993,896,728,390 | **8,993,896,728,390** |

Both ranges double an earlier inclusive all-length exclusion cap. The old caps are reduced denominator \(2072878565285123825897958\) and primitive quadratic height \(10^{16}\). The earlier proofs exclude all 25 rational and 20 quadratic candidates in those ranges. [Original R579 candidate receipt](endpoint-length-r579.json) · [Original R580 independent receipt](endpoint-length-r580.json)

## From endpoint congruences to word length

Write the signed factor as \(G_{\sigma,g}=5N_g-14\sigma T_g\) with \(\sigma\in\{-1,1\}\). The integer recurrence has positive trace for real \(c\), and for a nonempty word \(\lvert S_g(0)\rvert\le1\), so the signed factor is nonzero. At a hit, the primitive minimal polynomial \(M\) of \(c\), with positive leading coefficient, divides \(G_{\sigma,g}\) over \(\mathbb Z[c]\) by Gauss's lemma. Since \(c<1\), \(M\) is coprime to \(c-1\) over \(\mathbb Q[c]\). Dividing out any endpoint factor leaves an integer polynomial still divisible by \(M\).

Let \(n\) be the word length, \(m\) the number of central pullback rows, \(k=2^n-1\), \(K=160^k\), and \(D=\lvert M(1)\rvert/(2^{v_2(M(1))}5^{v_5(M(1))})\). At full retention \(T_g(1)=10K\). With full-retention reader numerator \(L_g\), the endpoint formulas give the following multiples of \(M(1)\), up to sign. [Endpoint proof and Taylor coefficients](endpoint-congruences.md)

| Endpoint | Signed factor or endpoint quotient evaluated at \(1\) | Necessary condition on \(D\) |
| --- | --- | --- |
| Nonmatching, \(L_g\ne28\sigma\) | \(5K(L_g-28\sigma)\) | \(D\mid (L_g-28\sigma)\) |
| Matching, simple, \(n\ne3m\) | \(24K(n-3m)/5\) | \(D\mid3(n-3m)\) |
| Matching, double, \(n=3m\) | \(K(300m-3871)/125\) | \(D\mid(300m-3871)\) |

The orbit of 576 products gives 144 seed vectors and 13 reader numerators. For either sign, the nonmatching endpoint test allows only divisors of \(\{1,3,7,11,13,21,23\}\). Every surviving candidate fails this test. A matching product ends on a side row, so \(0\le m\le n-1\).

For the simple case set \(E=D/\gcd(D,3)\). This removes one factor of 3 when present and preserves the other prime powers. A positive multiple of \(E\) in \(n-3m\) requires \(n\ge E\), and a negative multiple requires \(3-2n\le-E\). Since \(E\) is odd, the minimum allowed by these constraints is \(\min(E,(E+3)/2)\). The two branch counts that attain these arithmetic bounds are \(m=0\) and \(m=n-1\), respectively.

In the double case the congruence is impossible if \(3\mid D\). Otherwise \(r\) is the least positive residue of \(3871\cdot300^{-1}\) modulo \(D\), with \(r=1\) for \(D=1\). The least length allowed is \(3r\), reached arithmetically at \(m=r\). The coefficient \(300m-3871\) is nonzero for integer \(m\), so the matching order is at most two.

The replay restores the full 2- and 5-powers at all four minimizing arithmetic witnesses. For the simple branch the available valuations are \(5k+3+v_2(n-3m)\) and \(k-1+v_5(n-3m)\). For the double branch they are \(5k\) and \(k-3\) since \(300m-3871\) is odd and prime to 5. A lower bound on \(k\) suffices to verify these divisibilities without constructing \(K\). [R580 minimizing counts and valuations](endpoint-length-r580.json)

## Candidate search and replay

For a reduced rational \(a/b\) with \(b>0\), \(M(c)=bc-a\). The unimodular Farey parents strictly enclose the band. Their positive coprime integer combinations enumerate every fraction in range, with both coordinates bounded by the denominator cap. The 25 original numerator-prime exclusions are checked before applying the pooled zero-retention tests to the 70 new fractions. The same fraction, \(2770819527606285420676841/3408565956023620751859561\), minimizes both matching branches.

A quadratic \(M(c)=ac^2+bc+d\) has \(a>0\), \(\gcd(a,b,d)=1\) and height \(\max(a,\lvert b\rvert,\lvert d\rvert)\). The reused unimodular basis gives coordinate bounds \((20,14,6)\) at the doubled cap. The search checks every triple in that box for primitivity, positive nonsquare discriminant, and a root in the exact band. It also checks the conjugate exclusion on \([-7/25,7/25]\). The minimizing coefficient triples \((a,b,d)\) are \((15093221733668568,-7121273992161379,-4184794940071229)\) in the simple branch and \((18759636357427541,-6540914582965230,-7079352215404431)\) in the double branch. [Quadratic basis and conjugate bound](quadratic-height.md)

The constant-term tests use the signed valuation caps \(2,1,1\) at primes \(3,7,19\) and a pool of 1,044 uniform excluding primes. The replay rebuilds the 1,028-prime list through 10,000 from the squaring orbits, verifies the inherited prime witnesses, and compares the exact candidate table and minimizers against the original receipts. The R579 output is checked byte for byte. The manifest records the Farey parents, exact band, rational witness parameters, and the SHA-256 references for the original proofs, programs and outputs. [Replay inputs](endpoint-length-inputs.json)

```sh
python3 -IBS replay.py
```

The bounded claim applies to all nonempty native words under the pinned model, including accepted histories from tag 0. At the crossing it applies to finite equality with retention in the stated band and within the relevant cap. The arithmetic minima leave realization by an actual word open. The crossing retention's arithmetic class and finite attainment remain open. The separate depth-273 rooted baseline recorded in R579 uses the inherited matched-cover and accepted-tail hypotheses. The empty word has equality at every retention.
