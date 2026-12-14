# Leading coefficients and mandatory degree drops

Use the Pell seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the fixed laboratory Bell reader \(B\), and all 64 zero-based native gates at trureturing commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. One real retention \(c\) applies to every gate of a nonempty chronological word, with repeated addresses allowed. The hit condition is \(S_g(c)^2=196/25\). The two capped families below use the exact closed interval in the endpoint-length proof. [Model and signed polynomials](README.md) · [Exact endpoints and candidate enumeration](endpoint-length.md)

## Degree recurrence

For \(A_g=2G_g\), let \(D\) and \(O\) select the diagonal and off-diagonal entries. Use \(X_0=ww^{\mathsf T}\) and \(X_{j+1}=\bigl((D+cO)(A_gX_jA_g^{\mathsf T})\bigr)^2\). Trace normalization gives the physical score. Write \(d_j=\max_{i,k}\deg(X_j)_{ik}\) and \(R_j(t)=t^{d_j}X_j(1/t)\). For the next gate put \(C(t)=A_gR_j(t)A_g^{\mathsf T}\) and \(V(t)=O(C(t))+tD(C(t))\).

The lowest nonzero coefficient of \(V\) has exponent \(r=0\) when \(O(C(0))\ne0\). Otherwise \(C(0)\) is nonzero diagonal by invertibility. The coefficient of \(t\) is \(O(C'(0))+D(C(0))\), which has a nonzero diagonal, so \(r=1\). In both cases the lowest coefficient of \(V^2\) is the square of a nonzero real symmetric matrix and has positive trace. Therefore

\[
d_{j+1}=2d_j+2-2r,\qquad R_{j+1}(t)=t^{-2r}V(t)^2.
\]

A degree drop means \(r=1\), or \(d_{j+1}=2d_j\). The deficit from \(2^{n+1}-2\) at length \(n\) is \(\sum_{j=1}^n 2^{n-j+1}r_j\), where \(r_j\) denotes the flag at step \(j\) starting from step 1.

## Exact leading-matrix quotient

Start at the primitive matrix \(Q_0=ww^{\mathsf T}\). For each state \(Q\) and each gate \(g\), compute \(O(A_gQA_g^{\mathsf T})^2\). A zero image marks a degree drop. A nonzero image equals \(eQ'\), where \(e\) is the positive gcd of its entries. Its successor is \(Q'\). On a path without a drop, the actual leading matrix is \(\lambda_jQ_j\), with \(\lambda_0=1\) and \(\lambda_j=e_j\lambda_{j-1}^2\). In particular \(\lambda_n=\prod_{j=1}^n e_j^{2^{n-j}}\).

The quotient has \(1,26,45,24,4\) states at shortest lengths \(0,1,2,3,4\), totaling 100. The 6,400 gate-labelled edges consist of 896 zeros and 5,504 nonzero edges, all of the latter headed to nonseed states. Every edge content has prime support in \(\{2,3,5\}\). The complete table records each row-major primitive matrix, its first shortest word in gate order, and its array of 64 transitions. An array entry is either `null` for a zero or `[target_state, content]`, where the target state is its zero-based row index. [Original R580 table](leading-coefficient-r580.json)

For every nonseed state \(Q\), \(\operatorname{tr}Q>0\) and \(\left|\operatorname{tr}(BQ)/\operatorname{tr}Q\right|\le5/3\). For either sign \(\sigma\in\{-1,1\}\), the 41 distinct absolute terminal values \(\left|5\operatorname{tr}(BQ)-14\sigma\operatorname{tr}Q\right|\) have least common multiple \(2^3 3^2 \prod_{p\in P}p\), where

\[
\begin{aligned}
P=\{&7,11,13,17,19,23,29,43,53,67,73,79,131,139,179,181,193,199,229,\\
    &281,331,337,379,419,479,487,499,587,599,863,997,3389,4567,6967,10567,13367\}.
\end{aligned}
\]

## Compositional leading-coefficient restriction

At a finite exact hit the primitive minimal polynomial \(M\) with positive leading coefficient divides \(F_\sigma=5\operatorname{tr}(BX_n)-14\sigma\operatorname{tr}X_n\) in \(\mathbb{Z}[c]\) for the matching score sign, by Gauss's lemma. The trace is positive at every real retention and \(F_\sigma\) is nonzero because \(|S_g(0)|\le1\) for nonempty words. For a word without a degree drop, the \(5/3\) bound gives a nonzero signed terminal value and hence \(\deg F_\sigma=d_n\). It follows that

\[
\operatorname{lc}(M)\ \mid\
\left|5\operatorname{tr}(BQ_n)-14\sigma\operatorname{tr}Q_n\right|
\prod_{j=1}^n e_j^{2^{n-j}}.
\]

Thus \(\operatorname{lc}(M)\) has prime support in the 39-element set \(\{2,3,5\}\cup P\), with each prime of \(P\) occurring to exponent at most one. For \(2,3,5\) respectively, the first-edge valuation maxima are \((4,2,0)\), the all-edge maxima are \((16,2,2)\), and the terminal maxima are \((3,2,0)\). The weighted product gives the respective bounds \(20\cdot2^{n-1}-13,\ 2^{n+1},\ 2^n-2\) at length \(n\ge1\).

The R580 receipt also records the word \((0,1,1,39)\), whose degrees are \(0,2,6,12,26\). It has a physical equality above the band whose degree-25 minimal polynomial has leading prime 1423, outside the support above. The R581 independent witness checks are indexed by the provenance manifest. [Original witness records](leading-coefficient-r580.json) · [R581 review provenance](degree-drop-inputs.json)

## Mandatory drop under the two caps

For reduced rational \(a/b\), use \(\operatorname{lc}(M)=b\). For primitive quadratic \(ac^2+bc+d\) with \(a>0\), use \(\operatorname{lc}(M)=a\) and coefficient height \(\max(a,|b|,|d|)\). The endpoint-length replay enumerates both capped families and applies the constant-term and conjugate exclusions. Every survivor also forces a matching signed full-retention endpoint. The table gives the additional exclusions for words with full degree growth at every step.

| Family | Inclusive cap | Enumerated | After prior arithmetic filters | Outside-support factor | Repeated prime in \(P\) | Remaining with full degree growth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rational denominator | 4,145,757,130,570,247,651,795,916 | 95 | 29 | 29 | 0 | 0 |
| Quadratic coefficient height | 20,000,000,000,000,000 | 170 | 37 | 35 | 2 | 0 |

The repeated-prime cases are the quadratic triples \((1770327938226705,15859206488398494,-14061772455199736)\) at \(13^2\) and \((16151192786588223,7053443593837921,-16406519487905606)\) at \(7^2\). The candidate receipt gives the exact obstruction for every survivor. Consequently any nonempty exact hit under either cap must include a degree drop and have length at least \(498239397201043227488\) in the rational family or \(8993896728390\) in the quadratic family. [All 66 obstructions](degree-drop-root.json) · [Independent receipt](degree-drop-independent.json)

The result applies to accepted words from tag 0 with the same seed, reader, gate alphabet and common retention. At the global crossing it is conditional on the retention lying in the band and satisfying one cap, and on a nonempty finite word attaining equality there. The crossing retention's arithmetic class, nonempty finite attainment, strict finite excess at the crossing and equality of the finite and tail thresholds remain open. The empty word ties throughout the interval.

## Replay and provenance

Run `python3 -IBS replay.py` from this directory. The standard-library replay runs this check after endpoint length, using its reconstructed candidate rows and the same pinned gates and reader. It rebuilds all quotient rows, recomputes edge and terminal factorizations, and reproduces the root exclusion receipt byte for byte. It compares the independent receipt with the recomputed quotient and obstruction counts and binds it to the exact upstream inputs. The R577 and R578 rooted receipts supply the band. The separate R578 envelope transcribed the upper endpoint as 1,000 times the correct fraction, and the replay checks that discrepancy against the exact interval used here. [Replay](replay.py) · [Original paths and SHA-256 digests](degree-drop-inputs.json)
