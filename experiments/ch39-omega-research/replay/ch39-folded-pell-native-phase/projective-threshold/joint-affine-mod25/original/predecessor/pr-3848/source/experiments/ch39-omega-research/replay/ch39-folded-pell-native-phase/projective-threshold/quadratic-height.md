# Quadratic retentions in the closed Pell crossing band

Fix the seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the laboratory Bell reader \(B\), and the 64 native gates \(G_g\) at trureturing commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. Use one real retention \(c\) in the laboratory basis throughout a nonempty chronological word. Each step conjugates by its gate, pinches off-diagonals by \(c\), then squares and normalizes by the trace of the square. Here

\[
B=\begin{pmatrix}1&1&1&-1\\1&-1&-1&-1\\1&-1&-1&-1\\-1&-1&-1&1\end{pmatrix}.
\]

Let \(I=[L,U]\) be the exact closed band common to the original R576 and R577 receipts, with

\[
\begin{split}
L&=\frac{25403090729307389495492689515641211355364348609789811428867817400712726748211}
{31250000000000000000000000000000000000000000000000000000000000000000000000000},\\
U&=\frac{8128989033378364638557660645005187633716591555313029563006915400296807}
{10000000000000000000000000000000000000000000000000000000000000000000000}.
\end{split}
\]

If \(c\in I\) has degree two, write its primitive integer minimal polynomial as \(m(x)=ax^2+bx+d\) with \(a>0\). **Any finite equality \(S_g(c)^2=196/25\) requires \(\max(a,|b|,|d|)>10^{16}\).** At any coefficient height it also requires

\[
v_3(d)\le2,\qquad v_7(d)\le1,\qquad v_{19}(d)\le1,\qquad
c'\notin[-7/25,7/25],
\]

where \(c'\) is the real conjugate. Every odd prime that passes the R576 uniform exclusion test is coprime to \(d\). These results cover all nonempty words on the pinned alphabet, including the accepted native sublanguage rooted at tag \(0\).

## Signed threshold factors

Write \(A_g=2G_g\) and let \(P_x\) preserve diagonal entries and multiply off-diagonals by \(x\). The projective sequence begins at \(X_0=ww^{\mathsf T}\) and has recurrence \(X_j=P_x(A_{g_j}X_{j-1}A_{g_j}^{\mathsf T})^2\). Put \(N=\operatorname{tr}(BX_n)\), \(T=\operatorname{tr}(X_n)\), and \(H_\pm=5N\pm14T\). These are integer polynomials. At any real \(x\), conjugation by the invertible \(A_g\) carries a nonzero positive semidefinite matrix to another such matrix. Pinching preserves its positive trace and symmetry. Squaring a nonzero real symmetric matrix produces a positive semidefinite matrix with positive trace. Homogeneity identifies the normalized score with \(N/T\). At zero retention the score is a convex combination of diagonal signs and has magnitude at most \(1\). Thus both \(H_\pm(0)\) are nonzero.

An equality at \(c\) makes one of \(H_\pm(c)\) zero. Gauss's lemma gives \(m\mid H_\pm\) in \(\mathbb Z[x]\) for that sign, and hence \(d\mid H_\pm(0)\). In particular \(d\mid F_g(0)\), where \(F_g=H_-H_+\).

## Uniform odd-prime exclusions

For an odd prime \(p\) outside \(\{3,7,19\}\), set \(t=-19/9\bmod p\) and let \(r_j(n)=j^{2^{n-1}}\bmod p\) for \(j=16,81\) and \(n\ge1\). The R576 uniform exclusion test, independently audited in R577, requires both orbits to avoid \(-1\) from depth one. It also requires the dense orbit from 16 to avoid \(t,t^{-1}\) from depth one and the sparse orbit from 81 to avoid them from depth two.

The gate actions and reader placements are those of the [projective recurrence](README.md). Every dense placement occurs from depth one. Sparse occupied slots have the same reader sign at depth one, are split at depth two and attain all six placements from depth three. The replay verifies these placement transitions from the pinned gate rows. Up to a unit common scale, dense and sparse traces are \(2(1+r)\) and \(1+r\). In the dense same-sign or sparse split placements the signed factors are unit multiples of \(9r+19\) and \(19r+9\). Split dense placements and scalar diagonals give factors proportional to \(14T\), and same-sign sparse placements give factors proportional to \(9T\) and \(19T\). Avoidance of \(-1\) keeps each trace a unit, including after a scalar transition. The two avoidance conditions therefore keep both signed factors units for every nonempty word, so a passing prime is coprime to \(d\).

The orbits consist of fourth powers. For \(p\not\equiv1\pmod8\), the fourth powers exclude \(-1\). If \(t^{(p-1)/\gcd(4,p-1)}\ne1\bmod p\), they also exclude \(t\) and \(t^{-1}\). The full-orbit certificates below check both orbits from their initial residues against all three forbidden values, which suffices for the stated test.

## Valuations at the exceptional primes

At \(x=0\), the first gate produces one of the shapes \(16(1,1,16,16)\) and \(16(0,0,1,81)\) up to coordinate order. Later doubled signed permutations permute and square entries with a common factor of \(16\). A gate with entries \(\pm1\) sends a diagonal to a scalar diagonal with entry \(T^2\). At primes \(3,7,19\) the common scale is a unit at every step. Before a scalar transition the nonscalar ratios \(r\) are successive squares of \(16\) or \(81\), so each is zero or a fourth power. All three primes are \(3\bmod4\), so \(1+r\) is a unit. Every trace is therefore a unit, also after a scalar transition.

The reader signs are \((1,-1,-1,1)\). For dense states whose two \(r\) positions are split across the signs, and for scalar diagonals, \(N=0\). This gives valuation \(1\) at \(7\) for either signed factor, and valuation \(0\) at \(3,19\). In the sparse same-sign case \(N=\pm T\). The signed factors are then unit multiples of \(9\) or \(19\) at the three primes. In the dense same-sign and sparse split cases, the signed factors, up to signs and unit factors, are \(9r+19\) and \(19r+9\).

- At \(3\), the dense ratio is \(1\bmod3\). The sparse ratio is divisible by \(81\), so \(9r+19\) is a unit and \(19r+9=9(19r/9+1)\) has valuation \(2\).
- At \(7\), both starts and their successive squares are \(2\) or \(4\bmod7\). Both \(9r+19\) and \(19r+9\) are units.
- At \(19\), the two expressions reduce to \(9r\) and \(9\), with \(r\) a unit.

A separate closure of the squared gate-row actions modulo \(27,49,361\) confirms the bounds and sharpness for each sign. At these moduli the checker normalizes by the first unit. Each transition is homogeneous of degree two, so rescaling by a unit preserves the next projective state and both valuations. The respective closures have 23, 109 and 163 states. [Exact certificate](quadratic-certificate.json)

## Conjugate exclusion

The other real root of \(m\) is a zero of the same signed factor. To bound its score, at any last step write the prepinch matrix as \(D+O\) with \(D\) diagonal and \(O\) off-diagonal. Positive semidefiniteness before the pinch gives \(|O_{ij}|^2\le D_{ii}D_{jj}\), so \(\|O\|_F^2\le3\|D\|_F^2\). Write \(K=B-\operatorname{diag}(B)\). Its characteristic polynomial is \((z^2-1)(z^2-5)\), so \(\|K\|_{\rm op}=\sqrt5\). The replay checks \(K^4-6K^2+5I=0\) and \(\operatorname{tr}(K^2)=12\), which also give the norm since \(K\) is symmetric and has four eigenvalues. If \(Z=D+xO\) and \(y=|x|\|O\|_F/\|D\|_F\), then

\[
\left|\frac{\operatorname{tr}(BZ^2)}{\operatorname{tr}(Z^2)}\right|
\le 1+\frac{2\sqrt3\,y+\sqrt5\,y^2}{1+y^2}.
\]

The diagonal of \(B\) contributes at most \(\operatorname{tr}(Z^2)\) in magnitude because \(Z^2\) is positive semidefinite. The \(K\) contribution from \(D^2\) is zero. The cross terms are bounded by \(2|x|\sqrt3\|D\|_F\|O\|_F\), since \(\|KD\|_F=\|DK\|_F=\sqrt3\|D\|_F\). The contribution from \(x^2 O^2\) is at most \(x^2\sqrt5\|O\|_F^2\). Finally \(\operatorname{tr}(Z^2)=\|D\|_F^2+x^2\|O\|_F^2\).

For \(|x|\le7/25\), \(y\le7\sqrt3/25<1\). The displayed fraction is increasing on \([0,1]\) by differentiation. Replacing \(\sqrt5\) by \(9/4\) at the upper endpoint gives a fraction at most \(5523/3088<9/5\). Thus the magnitude is strictly below \(14/5\) throughout the closed conjugate exclusion interval.

## Exhaustive coefficient-height cut

Put \(M=10^{16}\), \(r=(L+U)/2\), \(s=\operatorname{round}(1/(U-L))\), \(u_i=\operatorname{round}(sr^i)\) for \(i=1,2\). For every coefficient triple at height at most \(M\) with a root \(c\in I\), map it to \(z=(a,b,u_2a+u_1b+sd)\). Then \(|z_1|,|z_2|\le M\) and

\[
|z_3|\le M\bigl(1+s(U-L)(U+r+1)/2\bigr).
\]

The rounding contributes at most \(M\), and \(m(r)-m(c)=(r-c)(a(r+c)+b)\) gives the remaining bound. The three rows of `COEFFICIENT_BASIS` in the [checker](replay.py) have determinant of absolute value \(1\). Their images under this map give a lattice basis. Taking absolute values in the inverse transformation proves that the three integer coordinates have absolute values at most \(10,7,3\), respectively. The exact filter keeps only positive leading coefficients, primitive triples, positive nonsquare discriminant and a root in \(I\). The rational endpoints cannot be roots of a retained irreducible quadratic. One root in the band changes the endpoint sign. Two roots in the band give positive endpoint values and put the vertex in the interior below zero.

There are 20 candidates. Seventeen have a constant coefficient divisible by a uniform excluding prime in the checked list. The three others are excluded by \(v_3(d)=3\) for the smallest-height candidate, \(v_7(d)=2\) for another, and the conjugate interval for the third. The \(7\)-adic candidate also meets the conjugate exclusion. The smallest-height candidate is

\[
1096110447654234x^2+1446890528507977x-1900490579439453,
\qquad 1900490579439453=27\cdot461\cdot152686637699.
\]

The prime checks certify primality by trial division or a single order certificate. At \(p=153671991206141\), the prime \(q=9838155647\) divides \(p-1\) and exceeds \(\sqrt p\). The checked identities \(2^{p-1}=1\bmod p\) and \(\gcd(2^{(p-1)/q}-1,p)=1\) force the multiplicative order of \(2\) at every prime divisor of \(p\) to be divisible by \(q\). Every prime divisor is therefore larger than \(\sqrt p\). At this \(p\), projection by exponent \((p-1)/5\) sends \(t=-19/9\) and \(t^{-1}\) to \(1\), while both projected starts have order \(5\) so their successive squares cannot reach \(1\). The prime also excludes \(-1\) from the fourth powers. At \(p=9835393\), both starts have order with a nontrivial odd factor since the \(2\)-part of \(p-1\) is \(128\) and neither start raised to \(128\) is \(1\). This odd factor persists under squaring and excludes \(-1\), which has order two. The checker exhibits an exponent for each start that sends it to \(1\) while moving \(t\) and \(t^{-1}\) away from \(1\). The other primes use the fourth-power test or exhaustive squaring orbits. [Per-candidate certificate](quadratic-certificate.json)

## Exact replay and original evidence

From the projective-threshold directory, run the Python standard-library replay with assertions enabled.

```sh
python3 -IBS replay.py
```

The replay constructs all 64 doubled gates in address order and compares them, the seed and the reader with the SHA-256-pinned phase model. It uses the source hashes already checked by the projective replay and tests the exact closed band recorded in both rooted receipts. It checks the signed valuation closures, reader norm identity, lattice bounds, prime certificates and per-candidate exclusions. It then reconstructs the R578 output byte for byte. R579 independently approved the result using a different lattice basis with coordinate bounds \((5,6,11)\), trace-normalized signed closures and independent prime checks. [R578 certificate](quadratic-certificate.json) · [Exact band extracts and original SHA-256 digests](quadratic-inputs.json) · [Phase model](../phase-envelope/model.json)

The port records the exact `retention_c_closed` and `eta_closed` fields from the R576 and R577 rooted receipts and the hashes of the full original receipts. The replay checks the pinned extracts and confirms that the strength band is \([1-U,1-L]\). SymPy 1.14.0 helped discover the original lattice basis and candidate prime factors. The replay checks those integers with standard-library arithmetic. The original proof credits Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [Methodology reference](https://arxiv.org/abs/2609.00065)

## Scope at the crossing

R577 separately gives a conditional depth lower bound of 271 for a remaining finite weak hit at native root tag 0 under the matched accepted-tail hypotheses and the full accepted fixed-strength depth-tail supremum \(196/25\) at a crossing in the inherited closed band. It also excludes reduced rational denominators through \(2072878565285123825897958\) for finite equality in this band. The quadratic obstruction here concerns nonempty finite equality throughout \(I\), including at a full-tail crossing if \(1-\tau\in I\) and a finite word attains the threshold there. The empty word has squared score \(196/25\) for every retention. The crossing retention's arithmetic and finite attainment remain open, including the possibility of quadratic retentions of greater height satisfying these restrictions. [Endpoint congruences](endpoint-congruences.md) · [Research #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)
