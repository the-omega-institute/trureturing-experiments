# Exact finite Pell threshold and arithmetic restrictions

Fix the Pell seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the frame-zero laboratory pinch, and the laboratory Bell reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), where \(E_{ij}\) are entries of the native nine-matrix square and indices start at zero. Take one real retention \(0\le c\le1\) for the entire finite chronological word \(g_1,\ldots,g_n\) on the 64 addressed native gates \(G_g\). The word may repeat addresses. The reader is
\[
B=\begin{pmatrix}1&1&1&-1\\1&-1&-1&-1\\1&-1&-1&-1\\-1&-1&-1&1\end{pmatrix}.
\]
The pin is `33b070763fe518b562f133e8d4abe9b2ea54f734`, tree `73d769caf4c5e6f478f8b8202b703f81be32292d`. The replay constructs \(A_g=2G_g\) from the two ordered Hurwitz rotors at address \(g=8l+r\) and checks a digest of the 64 address-ordered integer matrices extracted from the pinned table. [Native gate and square literals](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/Klein64NineMatrixSquare.lean) · [Laboratory fold and reader](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/PellLaboratoryTransport.lean) · [Pell seed and endpoints](https://github.com/the-omega-institute/trureturing/blob/33b070763fe518b562f133e8d4abe9b2ea54f734/D5/S3/Quantum/AURICOmega/SheetBeat/PellLaboratoryBellGap.lean)

## Exact polynomial

Put \(X_0=ww^{\mathsf T}\), let \(P_c\) fix the diagonal and multiply the off-diagonal entries by \(c\), and square by matrix multiplication.
\[
M_j=P_c(A_{g_j}X_{j-1}A_{g_j}^{\mathsf T}),\qquad X_j=M_j^2 .
\]
The iteration is over \(\mathbb Z[c]\). For real \(c\), symmetry and \(A_g^{\mathsf T}A_g=4I\) give \(\operatorname{tr}M_j=4\operatorname{tr}X_{j-1}\). The seed has trace 10, so induction gives \(\operatorname{tr}X_j=\sum_{i,k}(M_j)_{ik}^2>0\). On \([0,1]\) the physical fold uses \(G_g\) and divides each square by its trace. The common scale \(4\operatorname{tr}X_{j-1}\) in the projective inlet cancels when normalizing, giving physical state \(X_j/\operatorname{tr}X_j\).

With \(T=\operatorname{tr}X_n\) and \(N=\operatorname{tr}(X_nB)\), the squared Bell score equals \(196/25\) exactly when
\[
F_g(c)=25N(c)^2-196T(c)^2=(5N(c)-14T(c))(5N(c)+14T(c))=0.
\]
For a nonempty word \(F_g(0)<0\) because the output at \(c=0\) is diagonal with nonnegative entries and \(|N/T|\le1\). Each signed factor has degree at most \(2^{n+1}-2\) by the pinch-and-square degree recursion. Since the factors differ by \(28T\), a real equality root belongs to just one factor and has algebraic degree at most \(2^{n+1}-2\). The empty word has \(T=10\), \(N=28\) and equality at every retention.

## Four-prime restriction at every nonempty depth

The pinned \(A_g\) consist of 32 doubled signed permutations and 32 matrices with all entries \(\pm1\). The first diagonal at \(c=0\) consists of fourth powers of entries of \(A_gw\). Modulo any odd prime, it is a unit times a permutation of \((1,1,16,16)\) or \((0,0,1,81)\). On a diagonal \(x\), a doubled signed permutation gives \(16\) times a permutation of the entrywise square. A later all-\(\pm1\) gate gives the constant diagonal with entries \((\sum_i x_i)^2\).

Until the first such later gate, the relative entry \(r\) follows repeated squaring from 16 or 81. Up to the current unit scale, the dense form gives \(T=2(1+r)\) with \(N=0\) or \(\pm2(r-1)\). The sparse form gives \(T=1+r\) with \(N=\pm T\) or \(\pm(r-1)\). For \(N=0\) or \(\pm T\) the quantities to check are \(-196T^2\) and \(-171T^2\). The split-reader cases use
\[
25(r-1)^2-196(r+1)^2=-(9r+19)(19r+9).
\]
For each prime below, both squaring orbits avoid the zeros of \((r+1)(9r+19)(19r+9)\), and the prime is coprime to \(196\cdot171\). In particular, a later all-\(\pm1\) gate produces a nonzero constant diagonal. Subsequent gates preserve this form up to a unit, with \(N=0\) and \(T\ne0\). This proves \(T(0),F_g(0)\not\equiv0\bmod p\) for all nonempty words and each listed prime, even though the seed trace 10 vanishes modulo 5.

| \(p\) | Orbit from 16 | Orbit from 81 | R575 projective states | R576 raw states |
| --- | --- | --- | ---: | ---: |
| 5 | 1 | 1 | 7 | 8 |
| 13 | 3, 9 | 3, 9 | 19 | 41 |
| 29 | 16, 24, 25 | 23, 7, 20 | 55 | 63 |
| 31 | 16, 8, 2, 4 | 19, 20, 28, 9 | 61 | 70 |

At an exact nonempty hit, the primitive integer minimal polynomial \(m\) of the retention, taken with positive leading coefficient, divides \(F_g\) over \(\mathbb Z[c]\) by Gauss's lemma. Therefore \(m(0)\mid F_g(0)\) and
\[
\gcd(m(0),58435)=1,\qquad 58435=5\cdot13\cdot29\cdot31.
\]
For reduced retention \(a/b\), this requires \(\gcd(a,58435)=1\) with arbitrary denominator \(b>0\). In reduced strength coordinates \(\tau=u/v\) with \(c=1-\tau\), the restriction is \(\gcd(v-u,58435)=1\). Positive valuation of an algebraic retention at a prime above any of the four rational primes also excludes equality. In the local ring at that prime, \(F_g(c)\) then reduces to the unit \(F_g(0)\).

The result applies to every admitted native root-tag-0 realization, and hence to any nonempty exact equality witness at the full accepted fixed-strength depth-tail crossing under its own hypotheses. The crossing retention's arithmetic and finite attainment remain open. Boundaries for strict overshoot require a separate finite-score argument. [Rooted comparison through depth 261](../residual-optimizer/README.md) · [Research #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

## Endpoint congruences and multiplicity

At a signed exact hit with \(c<1\), the primitive integer minimal polynomial also satisfies a divisibility condition at \(1\). The condition uses the word's signed full-retention score. At a matching endpoint the signed factor has a simple or double zero according as \(n\ne3m\) or \(n=3m\), where \(m\) counts central pullback rows. Dividing out that zero gives the stronger endpoint congruence. [Proof and exact replay](endpoint-congruences.md)

## Dyadic exclusion at every positive depth

For reduced rational retention in the fixed model, the residue classes `5 mod 8`, `7 mod 8` and `3 mod 16` with odd denominator exclude exact ties at every positive depth. For real algebraic retention the same exclusion holds when the primitive polynomial of `t = (1-c)/2` has a root in one of the tested residue classes. The replay checks 11,670 labelled edges across 14 closed residue graphs. [Proof and Git-free replay](dyadic.md)

## Quadratic coefficient height in the closed band

For degree-two retention in the closed R576–R577 band, any nonempty finite equality requires primitive minimal-polynomial height greater than \(10^{16}\). The replay excludes all 20 candidates through that inclusive height. At any height, equality also requires \(v_3(m(0))\le2\), \(v_7(m(0))\le1\), \(v_{19}(m(0))\le1\), and a real conjugate outside \([-7/25,7/25]\). The result is a written proof with exact replay. [Proof](quadratic-height.md) · [Original R578 certificate](quadratic-certificate.json)

## Endpoint word lengths in the closed band

For the fixed model and shared retention above, the endpoint congruences bound the length of any nonempty exact hit in the same closed band. Through reduced rational denominator `4145757130570247651795916`, the lower bound is `498239397201043227488` gates. Through primitive quadratic coefficient height `20000000000000000`, it is `8993896728390` gates. Both are necessary arithmetic bounds. [Endpoint word-length proof and replay](endpoint-length.md)

## Leading coefficients and mandatory degree drops

The exact 100-state leading-matrix quotient controls words whose matrix degree reaches \(2d+2\) at every step of input degree \(d\). A minimal polynomial of an exact hit along such a word has leading coefficient supported on 39 primes and squarefree away from \(2,3,5\). This restriction excludes all 29 rational and 37 quadratic candidates left by the prior arithmetic tests. Any nonempty exact hit under the two endpoint-length caps must therefore contain a step of degree \(2d\), and the endpoint length bounds still apply. [Proof, full quotient and candidate exclusions](degree-drop.md)

## Capped exclusion of exact nonempty ties

In the inherited closed band, every nonempty word avoids squared score 196/25 through the rational denominator and quadratic coefficient height caps above. The replay extends the mandatory degree-drop check with exact terminal products, finite residue closures and squaring-orbit certificates. The global crossing's arithmetic class, equality outside the caps and strict finite overshoot remain open. [Capped exclusion proof and replay](capped-exclusion.md)

## Doubled arithmetic caps

The same all-length exact exclusion holds in the inherited closed band through reduced rational denominator `8291514261140495303591832` and primitive real quadratic coefficient height `40000000000000000`. The replay enumerates 378 rational and 1,342 quadratic polynomials, then checks all 417 new arithmetic survivors after the smaller-cap proof. [Doubled-cap proof and replay](larger-cap.md)

## Joint affine point residues modulo 25

For the fixed model above, a nonempty finite word cannot attain squared score 196/25 when a primitive integral polynomial with irreducible rational image vanishes at \(X=(1-c)/2\) and has a root in \(\{2,7,9,12,14,17,19,24\}\) modulo 25. Lifts 4 and 22 and the global crossing remain open. [Proof, original receipts and replay](joint-affine-mod25/README.md)

## Portable replay and original evidence

From this directory run `python3 -IBS replay.py` with Python 3.8 or newer. The script uses the standard library and reads the sibling phase-envelope model to check the gate order and classify endpoint frames. It succeeds with exit zero after comparing the exact results with the original receipts. [Replay](replay.py) · [Phase envelope model](../phase-envelope/model.json) · [Original receipts and SHA-256 digests](evidence.json) · [Quadratic inputs and provenance](quadratic-inputs.json)

- The root polynomial receipt covers 89 words, including the empty word, at four rational retentions. The R575 independent polynomial receipt covers 103 nonempty words at five rational retentions. The replay recovers the root degree and endpoint counts, the R575 depth-one derivatives, and the four simple rational interior hits at \(163/187\) on addresses \(2,4,50,52\). The R575 full-retention orbit census, non-even example and other modulo-5 projective reductions are retained as original observations.
- R575's four-prime receipt gives 512, 1,280, 3,584 and 3,968 transitions through the trace-one quotient, including the initial step. R576 gives 576, 2,688, 4,096 and 4,544 transitions on the raw residues. The replay closes the raw states under the 64 actual successors, checks each trace and integer threshold, and recovers the quotient using the nonzero trace of each reached state. R576 also compares the normalized and projective states for 67 words at seven rational retentions, including \(1/p\) for the four primes. The portable run checks all sampled prefixes by exact rational arithmetic.
- Each receipt's original bytes can be recovered by loading its `original` object with insertion order preserved and emitting Python `json.dumps(original, indent=2) + "\n"`. The replay checks each recovered hash. The original R576 Lean bridge patch, independently recompiled in R577, has SHA-256 `84a92bf08e6f4ff476ad595c5ad7d2c8a62665e546976c2cacc5fba63b511d51`. That candidate checks the evaluated real equality bridge. The integer-polynomial and prime-divisibility arguments here are written mathematics.
