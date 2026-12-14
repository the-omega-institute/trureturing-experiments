# Capped exclusion of exact nonempty Pell ties

Fix the seed, laboratory Bell reader and 64 addressed gates of the [projective model](README.md), with one retention for the entire chronological word. In the inherited closed retention interval, every nonempty word avoids the squared score 196/25 at a rational retention with reduced denominator at most 4,145,757,130,570,247,651,795,916 or a real quadratic retention with primitive coefficient height at most 20,000,000,000,000,000. The result applies to accepted histories in that model. The empty word ties at every retention. The global crossing's arithmetic class, finite equality outside these caps and strict finite overshoot remain open.

## Reduce to a first drop and a matching product

For retention \(x\), write \(X_0=ww^{\mathsf T}\) and \(X_{j+1}=[P_x(A_gX_j A_g^{\mathsf T})]^2\), with \(A_g=2G_g\) and \(P_x=D+xO\), where \(D\) is diagonal projection and \(O=I-D\). The trace stays positive because pinching preserves the positive trace of the conjugated symmetric matrix and squaring gives the sum of squared entries. At a signed hit with sign \(\sigma\), the primitive integer minimal polynomial \(M\) divides
\[
F_\sigma=5\operatorname{tr}(BX_n)-14\sigma\operatorname{tr}(X_n)
\]
over the integers by Gauss's lemma. The signed polynomial is nonzero since \(|S(0)|\le 1\) for nonempty words.

The inherited replay enumerates 95 rational and 170 real quadratic candidates. The earlier arithmetic tests leave 29 rational and 37 quadratic candidates. Each surviving candidate requires a [degree drop](degree-drop.md). At \(x=1\), the cumulative orthogonal product \(U\) gives \(X_n=160^{2^n-1}(Uw)(Uw)^{\mathsf T}\). For nonzero \((Uw)^{\mathsf T}B(Uw)-28\sigma\), its absolute part coprime to 10 belongs to \(\{1,3,7,11,13,21,23\}\) across all products and signs. The part of \(|M(1)|\) coprime to 10 divides none of these values for any survivor. The exact product check also gives \(U^{\mathsf T}BU=\sigma B\) whenever the endpoint difference vanishes. Thus a capped hit requires a matching terminal product with the same sign as the hit.

## Moving frame and residue closures

For \(Y=U^{\mathsf T}XU\), the next moving-frame update is \(16[xY+(1-x)\Pi_fY]^2\), where \(\Pi_f\) is diagonal projection in the updated row frame. The product closure of the 64 gates has 576 products and three row frames. The seed and all updates lie in the subspace of matrices
\[
V(a,b,c,d,e,f)=
\begin{pmatrix}
a&b&c&d\\
b&e&f&-c\\
c&f&e&-b\\
d&-c&-b&a
\end{pmatrix},\qquad b=c.
\]
The replay derives the projection columns directly and checks squaring and the reader on the coordinate basis and its pairwise sums. Before a drop, the next primitive leading matrix is the square of \(Y-\Pi_fY\) with positive content removed. If the off-diagonal leading part vanishes, the next coefficient of the unsquared polynomial has a nonzero diagonal. Its real symmetric square is nonzero, so degree changes from \(d\) to \(2d\). Otherwise it changes to \(2d+2\). The replay checks the nine-state first-drop table against 54,272 labeled transitions in 848 reachable contexts of the inherited laboratory quotient.

A subset of cumulative products starts at \(\{I\}\) and advances by taking every gate successor and retaining those in the prescribed next row frame. This gives the exact lifts by induction on frame length. The 24 reachable subsets track whether a terminal product can be one of the 16 matching products. All matches are in the two side frames. At a match the readout is \(\sigma[10(a+2b+2c-d-e-f)-28(a+e)]\).

Choose a modulus \(m\) and finite residue \(h\) with \(M(h)=0\bmod m\). Divisibility forces \(F_\sigma(h)=0\bmod m\). For 45 candidates the checker builds the reachable graph of the matrix modulo units, the leading state or permanent drop marker, and the exact product subset. Clearing the projection denominator and dropping the fold's fixed scale change only units in these odd prime moduli. The update squares unit factors and the readout is linear, so unit normalization preserves the zero test. The checker explores all three successors of every state and tests each transition with a drop and a possible matching endpoint. It retains the zero residue state whenever reached.

## Squaring orbits and modulo nine

For 18 candidates the certificate uses a prime root at \(-1\). In coordinates \((u,v,z,H,K)=(a-d,e+f,b+c,a+d,e-f)\), squaring maps to \((u^2+z^2,v^2+z^2,(u+v)z,H^2,K^2)\). The two side pinches send the coordinates to \((H,K,-z,u,v)\) and \((K,H,-z,v,u)\). The central pinch sends them to \((v,u,z,K,H)\). From the seed \((8,2,4,0,0)\), each central step before the first side swaps \(u,v\) and multiplies the rank-one block by 10 after squaring, up to the common factor 16. A matching endpoint requires a side. The first side gives \(z=0\), pairs \((4,4)\) and \(\{16,1\}\) up to units. Thereafter side steps swap the pairs and the central step preserves them up to reversal, with each entry squared. At depth \(k\) after the first side put \(r=4^{2^k}\). The matching readout divided by \(-2\sigma\) and a unit is one of \(7(r+1)^2\), \(2(r+1)(r+6)\), or \(2(r+1)(6r+1)\). The exact prime and order certificates exclude \(-1,-6,(-6)^{-1}\) from the squaring orbit. The replay checks subgroup membership or closed squaring orbits, including orbits projected by a fixed power.

The three remaining candidates have indices 3, 24 and 59 in the zero-based list of rational candidates followed by quadratic candidates. They use residues 6, 0 and 0 modulo 9, respectively. A full-matrix closure allows either terminal side frame after a drop and checks the readout on literal residues. The sizes at residues 0, 3 and 6 are 21, 26 and 26, respectively.

## Exact replay and provenance

Run the normal entry point with Python 3.8 or newer and assertions enabled.

    python3 -IBS replay.py

The replay rebuilds the inherited enumerations, checks a witness for each of the 66 survivors, and regenerates 23 prime graphs with 44,159 states and 132,477 labeled transitions. The compact certificate uses 12,608 bytes. Its graph selection minimizes the sum of closure-state counts among the closed prime graphs in the original R582 scan. The original receipt uses 24 graphs with 47,161 states. The provenance manifest identifies the preserved original programs and receipts by SHA-256. [Compact certificate](capped-exclusion-certificate.json) · [Provenance](capped-exclusion-inputs.json)
