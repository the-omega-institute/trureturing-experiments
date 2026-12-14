# A dyadic obstruction for finite Pell threshold ties

In the fixed laboratory model, every nonempty finite native word avoids squared Bell score \(196/25\) at any rational retention \(c\in[0,1]\) with odd reduced denominator and
\[
c\equiv5\pmod8,\qquad c\equiv7\pmod8,\qquad\text{or}\qquad c\equiv3\pmod{16}.
\]
Each congruence uses the inverse of the denominator in the corresponding residue ring. The exclusion covers every depth in each specified class.

For real algebraic \(c\in[0,1]\) of any degree, put \(t=(1-c)/2\) and let \(Q\) be its primitive integer minimal polynomial in the variable \(t\). Equivalently, \(Q\) is the primitive part of \(M(1-2t)\), where \(M\) is the primitive minimal polynomial of \(c\). Every nonempty finite word avoids the threshold if any listed residue is a root of \(Q\).

| Modulus \(m\) for the state | Residue \(r\) with \(Q(r)=0\pmod m\) | State counts per tested residue |
| --- | --- | --- |
| 8 | \(r\equiv2\pmod4\) | 7, 7 |
| 16 | \(r\equiv1\pmod4\) | 12, 14, 12, 14 |
| 64 | \(r\equiv7\pmod8\) | 478 each |

The modulus conditions carry no upper bound on rational denominator or algebraic degree or height. The rational claim requires an odd reduced denominator. The inherited retention band is used only for the density construction. The two signed endpoint divisibilities still hold on that dense family, including after removing content.

## Integral coordinates and the terminal score

Use the laboratory diagonal pinch followed by squaring at every beat, with one retention shared by the whole word. Fix the seed \(w=(2,1,1,-2)^{\mathsf T}\) with physical state \(ww^{\mathsf T}/10\), the fixed laboratory Bell reader \(B\), and all 64 gates in zero-based address order at native commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. Let \(U\) be the chronological gate product at a prefix. Use the moving orthonormal basis given by multiplying
\[
\frac1{\sqrt2}(e_0-e_3,\ e_1+e_2,\ e_0+e_3,\ e_1-e_2)
\]
by \(U\). Represent the state, up to positive scalar, by the two blocks
\[
\begin{pmatrix}u&z\\z&v\end{pmatrix}\oplus\operatorname{diag}(h,k),
\qquad (u,v,z,h,k)_0=(4,1,2,0,0).
\]
Put \(s=1-t\). For each pair listed below replace its entries by \((s a+t b,t a+s b)\) simultaneously, then apply the indicated multiplier to \(z\).

| Retained row | Pairs | Multiplier for \(z\) |
| --- | --- | --- |
| 1 | \((u,h),(v,k)\) | \(1-2t\) |
| 2 | \((u,k),(v,h)\) | \(1-2t\) |
| 3 | \((u,v),(h,k)\) | \(1\) |

The subsequent square sends the mixed tuple to
\[
(u^2+z^2,\ v^2+z^2,\ z(u+v),\ h^2,\ k^2).
\]
Both operations have integer polynomial coefficients in \(t\). The pinned native tree is `73d769caf4c5e6f478f8b8202b703f81be32292d`. The replay reconstructs the address-ordered doubled gates and checks the gate and model digests. [Projective recurrence and native sources](README.md)

The frame verifier builds the closure of all 64 gates and computes the pulled-back laboratory diagonal on the five block basis directions at each of the 576 frames. At \(t=1/2\) this is exactly the laboratory diagonal projection. The pinch interpolates linearly between the identity at \(t=0\) and that projection at \(t=1/2\), which proves the table at every \(t\). Squaring commutes with orthogonal transport and with the choice to work projectively. For real \(c\in[0,1]\) the pinch preserves positive semidefiniteness and trace. A positive-trace input squares to a positive-trace output.

At a matching terminal frame \(U^{\mathsf T}BU=\sigma B\), with \(\sigma=\pm1\), the last row is 1 or 2. The signed score \(\sigma S\) has numerator \(2u-2v+4z\) and denominator \(T=u+v+h+k\). Define the integral polynomial readout
\[
H=10z-2u-12v-7(h+k).
\]
It is half of \(5(2u-2v+4z)-14T\). In the doubled-gate convention write the laboratory output as \(\lambda_n\) times the transported block matrix. Then \(\lambda_0=2\) and \(\lambda_{j+1}=16\lambda_j^2\), so \(\lambda_j\) is a positive constant independent of \(c\). For \(N=\operatorname{tr}(BX_n)\) and \(T_{\rm lab}=\operatorname{tr}(X_n)\) the matching signed factor obeys
\[
\sigma(5N-14\sigma T_{\rm lab})=2\lambda_n H.
\]
For \(c\in[0,1]\) the matching-frame numerator of \(\sigma S\) is nonnegative and \(T_{\rm lab}>0\), so squared score \(196/25\) requires this signed factor to vanish. All other terminal frames give \(|S|\le2\). The coefficient identity is used over the integers before reduction modulo any power of two.

For the last two assertions, introduce the trace-one coordinates
\[
(x,a,b,q)=\frac{(2z,\,u-v+h-k,\,u-v-h+k,\,u+v-h-k)}{T}.
\]
They start at \((4/5,3/5,3/5,1)\). The three pinch rows retain respectively \(a\), \(b\), and \((x,q)\), scaling the other coordinates by \(c\). Squaring sends them to
\[
\frac{2(x(1+q),\ a+bq,\ b+aq,\ q+x^2+ab)}
{1+2x^2+a^2+b^2+q^2}.
\]
Consequently they stay nonnegative. Positive semidefiniteness gives \(2|z|\le u+v\) and nonnegative diagonal entries, so all four coordinates are at most one. The matching score is \(2x+a+b\). For each other frame the verifier checks that the sum of positive coefficients in its score form in \((x,a,b,q)\) is at most 2 and the sum of absolute negative coefficients is at most 2. These coefficient checks use the actual frame-conjugated reader. [Prior exact terminal language][lang]

## Residue closure

For any integer residue of \(t\), exactly one diagonal coordinate stays odd and \(z\) stays even. Indeed, the paired mix either swaps each pair or keeps its order modulo 2. The square then preserves diagonal parities and the evenness of \(z\). This permits direct reduction of the five block coordinates without trace division.

For each \(r\) in the theorem, the replay starts from \((4,1,2,0,0)\) modulo \(m\) and closes the set under the three pinch-square successors at \(t=r\). For every edge of row 1 or 2 it asserts that the endpoint has \(H\ne0\pmod m\). A native word follows a path through this graph by induction on depth. The graph includes all row sequences, which suffices since the last row of a matching native word is a side row. Testing successor edges includes returns to previously visited states and leaves the empty word out of the exclusion. Across the 14 graphs the replay checks 11,670 edges.

The first row of the theorem also has a seven-state certificate. For both \(r=2\) and \(r=6\) modulo 8, the three successors of each tuple are given by the same table.

| State | Tuple | Row 1 | Row 2 | Row 3 |
| --- | --- | --- | --- | --- |
| A | \((4,1,2,0,0)\) | B | C | D |
| B | \((4,5,6,0,4)\) | E | F | G |
| C | \((4,5,6,4,0)\) | E | F | G |
| D | \((0,5,2,0,0)\) | B | C | D |
| E | \((4,5,2,0,4)\) | B | C | D |
| F | \((4,5,2,4,0)\) | B | C | D |
| G | \((0,5,6,0,0)\) | E | F | G |

The possible side outputs B, C, E and F all have \(H\equiv4\pmod8\). For any fixed matching nonempty word the graph certifies a nonzero polynomial \(H_W(t)\). A real threshold tie would give \(H_W(t)=0\), so Gauss's lemma would give \(Q\mid H_W\) in \(\mathbb Z[t]\). A residue root of \(Q\) would force \(H_W(r)=0\pmod m\), contradicting the graph. The rational classes follow since for rational \(c\) of odd reduced denominator the denominator of \(t=(1-c)/2\) is also odd when the numerator of \(c\) is odd. Evaluating its primitive linear polynomial modulo \(m\) then gives the prescribed residue \(r\).

## Retentions that pass both endpoint tests

Fix a degree \(d\ge1\) and an interior point \(\xi\) of the inherited closed retention band. Take \(b_j=41^j\) and use the Chinese remainder theorem to choose \(a_j\) nearest to \(b_j/\xi^d\) subject to
\[
a_j5^d\equiv b_j\pmod{2^{4+v_2(d)}},\quad
a_j\equiv0\pmod7,\quad a_j\equiv3\pmod9,\quad a_j\equiv1\pmod{41}.
\]
The progression period is fixed for each \(d\). Thus \(\alpha_j=(b_j/a_j)^{1/d}\) tends to \(\xi\), with \(a_j>b_j\) for all sufficiently large \(j\). The polynomial \(M_j(c)=a_jc^d-b_j\) is primitive since \(41\nmid a_j\), and its reciprocal is Eisenstein at 3. Its degree is exactly \(d\) and its height tends to infinity. The content of \(M_j(1-2t)\) is a power of 2, since the substitution is invertible modulo every odd prime. Its 2-adic valuation is at most \(1+v_2(d)\) by the linear coefficient \(-2 d a_j\). The chosen congruence therefore makes the primitive part vanish at \(t=-2\equiv6\pmod8\). The theorem excludes \(\alpha_j\) at every finite positive depth.

For the endpoint checks, put \(D=a_j-b_j\) and use the actual native word \((11,16)^D\). This is an identity pair with row itinerary \(31\), accepted from root tag 0 with positive sign. It has depth \(n=2D\) and central count \(D\). Use the integer-polynomial convention of the projective recurrence, with doubled gates and seed \(ww^{\mathsf T}\). Write \(F=5\operatorname{tr}(BX_n)-14\operatorname{tr}(X_n)\) in that convention and \(G=F/(1-c)\). The contact is simple since \(n-3D=-D\), and the matching contact formula gives
\[
G(1)=-24\,160^{2^n-1}D/5.
\]
At zero retention the first trace is \(1312=2^5\cdot41\). The second beat gives a scalar matrix and the trace recursion is \(T_{k+1}=4T_k^2\) for \(k\ge1\). Thus \(F(0)=G(0)=-14T_n\) has prime support \(\{2,7,41\}\), with \(v_{41}=2^{n-1}\) and \(v_2=7\cdot2^{n-1}-1\). The content of \(G\) divides \(G(0)\) and \(G(1)\), so its support lies in \(\{2,7\}\) because \(41\nmid D\). The content of \(F\) is the same by Gauss's lemma. Removing it preserves \(b_j\mid F(0)\) for large \(j\), since \(2^{n-1}\ge j\). It also preserves \(D\mid G(1)\). Here \(7\nmid D\), and the factor \(24\,160^{2^n-1}/5\) alone has 2-adic valuation \(5\cdot2^n-2\), greater than the bound on the content's valuation at every \(n\ge2\). [Matching contact](endpoint-congruences.md) · [Native row language](../../ch39-folded-pell-native-language.md)

This constructs a dense family in the inherited band for every fixed degree. The same-word endpoint criteria pass, while the dyadic obstruction excludes equality for every nonempty word. The statement concerns finite exact ties. The global crossing retention, its finite attainment outside the certified classes and strict finite overshoot remain open. The empty word ties throughout the band.

## Exact replay

From this directory, run the following with Python 3.8 or newer.

```sh
python3 -IBS dyadic.py
python3 -IBS dyadic.py --graphs > graphs.json
```

The standard-library replay checks the frame identities and 14 graphs against the pinned digest, counts, reachable-state hashes and side readouts. It also reconstructs four exact endpoint-admissible examples at degrees 1, 2, 3 and 8. The complete projective entry point is `python3 -IBS replay.py`. [Inputs and expected results](dyadic-inputs.json) · [Phase model](../phase-envelope/model.json)

Each exported graph uses zero-based indices into the lexicographically ordered list of five-tuples. The three entries of a successor list follow row order 1, 2, 3. To check closure independently, start with the listed root, recompute all three transitions per state and verify their listed destinations. Check the side readout at every row-1 and row-2 destination, even when that destination was already reached. Iterating reachability by union from the root must recover all listed states. For a separate matrix check on the recurrence, pull back the laboratory reflection \(2D-I\) with the doubled native frame and block basis, form \((1-t)I+t(2D-I)\) as an operator on block matrices, and square the resulting matrix before reducing its entries. This recovers the same destinations using ordinary matrix multiplication. The seven-state table above also gives a hand check modulo 8.

[lang]: ../../ch39-folded-pell-native-language.md
