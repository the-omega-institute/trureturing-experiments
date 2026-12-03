# Dyadic Wilson measurements of the two fixed high-flux lifts

The archived opposite-index connections \(A\) and \(B\) have identical periodic four-axis links at \(N=13\) and \(N=26\). At \(N=52\), the real \(e^c\) Wilson trace of one oriented \(12\) plaquette distinguishes them. The first dyadic grid on which every principal flux is unaliased is \(N=416\). Based Wilson traces there recover the unordered curvature lines and their signed continuum indices \((-628456917,151382091)\). An independent gap and subdivision proof gives the same two **spectral overlap indices** at \(N=1664\) and every subsequent dyadic grid for the archived four-axis kernel. These are written proofs with an integer and rational replay. [Fixed pair][pair] · [Native-grid mass-gap comparison][mass] · [Four-axis kernel][kernel]

## Fixed fields and first distinguishing loop

Keep the original clocks, the sixfold flat twist, the actual-zero input of the mass-gap comparison, the original spin choice, and the representation \(R=\overline{\mathbf5}_F\otimes\det W\). The following formulas also hold for any fixed shared clock and any spin structure. Use the positively oriented \(z\) coordinates of the four-axis reference kernel, whose tangent steps in the old marked coordinates are \(b=(E_1,E_2-E_1,E_3,E_3+E_4)\). If \(f\) is an archived line flux in the old coordinates, let \(c_{ij}=-f(b_i,b_j)\). The minus sign is flavor duality. The character \(\det W\) is flat. The table gives the \(12,13,34\) entries of \(c\). The other three entries vanish identically on every line. The last line is the negative of the first, and the first and fourth share curvature. [Representation and period convention][kernel]

| Curvature line | \(A\) | \(B\) |
| --- | ---: | ---: |
| \(u,M\) | \((-6423,14534,43602)\) | \((5069,-14534,-43602)\) |
| \(v\) | \((72670,-6423,-19269)\) | \((-72670,5069,15207)\) |
| \(w\) | \((-66247,-8111,-24333)\) | \((67601,9465,28395)\) |
| \(M^*\) | \((6423,-14534,-43602)\) | \((-5069,14534,43602)\) |

Write \(M_N=N^2\). In the canonical triangular gauge the \(i\)-link phase in turns at \(n/N\) is
\[
\frac{\sum_{j<i}c_{ji}n_j}{N^2}+\frac{\tau_i}{N}
-\mathbf1_{n_i=N-1}\frac{\sum_{j>i}c_{ij}n_j}{N}.
\]
Here \(\tau_i\) contains the old flat term evaluated on \(b_i\), with the prescribed representation and spin, and the curvature correction \(-\frac12\sum_{k<l} f_{kl}(b_i)_k(b_i)_l\). This correction preserves transport along the four marked axis periods when changing coordinates. The covariant shift in the kernel uses inverse physical transport. Throughout the measurements use the physical forward transport around \(+i,+j,-i,-j\), which has eigenvalue \(\exp(2\pi i c_{ij}/M_N)\). The seam term gives the same result across the boundary. All flat terms cancel on each of these plaquettes. [Periodic-link derivation][kernel]

The differences of the two parameter pairs are \((-11492,29068)=676(-17,43)\) in \((a,b)\). Thus the old flux differences are multiples of \(676\), and so are the \(c_{ij}\) differences. The \(\tau_i\) differences are multiples of \(338\). Both \(N=13\) and \(N=26\) divide \(338\), and their squares divide \(676\). The link formula then gives equality in common vertex frames on both grids, even at seams. This proves equality of every Wilson trace, including traces of winding paths, before any choice of line labels. The \(N=26\) equality applies to the fixed pair. For example, their \(u\)-line \(13\) plaquette is \(-1\) on this grid, whereas the low-flux reference gives \(+1\) there.

At \(N=52\), take the ordinary real trace of the \(12\) plaquette at the origin in \(R\). The multisets of centered integer numerators, with denominator \(2704\), are
\[
\begin{aligned}
A&:\ \{-1351,-1015,-1015,-338,1015\},\\
B&:\ \{-339,-339,1,338,339\}.
\end{aligned}
\]
The replay uses Machin's identity and the alternating arctangent series to bound \(\pi\) between \(3.14159\) and \(3.14160\). Taylor's theorem through degree \(21\) bounds each cosine, including its remainder, with rational endpoints. The two real traces are strictly in \((-3,-2)\) and \((3,4)\), respectively. They remain distinguishable after an absolute trace error of at most \(2\), in ordinary trace units. Normalized trace divides these bounds by five. This one loop uses the archived representation on actual refined straight links. It can be read in either traversal direction and requires no line labels or change of charges, twists, or flux parameters. The coarser link equality proves that \(j=2\) is sharp for the specified class of loops.

For a measurement known to come from the archived pair, this real trace already determines the corresponding signed continuum index. The same conclusion follows over the full integral Hodge family with the archived exact action as prior data. With \(E=1320479594970\), the source action equation is equivalent to
\[
(43a+17b)^2 + 8956 b^2 = 43 E/30 .
\]
The replay bounds \(\lvert b\rvert\le 14537\) and takes the exact integer square root of the remaining discriminant for each candidate. The solutions are \(\pm(6423,-14534)\) and \(\pm(-5069,14534)\). Simultaneously negating \(a,b\) conjugates each contractible plaquette and preserves both the real trace and the index. The native construction's additional congruence \(a=1,\ b=0\bmod 338\) retains precisely \(A,B\). The \(N=52\) index inference here uses the fixed pair or the exact action and Hodge family hypothesis. [Action formula][pair]

## Principal flux and based traces

For either fixed field the maximum coordinate flux is \(72670\), and
\[
208^2 < 2\cdot72670 < 416^2 .
\]
Hence \(j=5\) is first for both fields. At \(N\ge416\) the principal logarithm of each plaquette has eigenvalues \(c_{ij}/M_N\) after division by \(2\pi i\). Multiplying by \(M_N\), or summing over one coordinate two-torus, gives the integral periods with no alias. The following values use the centered representatives in \([-M_N/2,M_N/2)\) on even grids. The \(N=26\) row uses the indicated arbitrary value at the branch cut. Every entry in the last column is a sum of Pfaffians of centered fluxes.

| \(j\) | \(N\) | Branch and flux | \(\sum\mathrm{Pf}\) for \(A,B\) |
| ---: | ---: | --- | ---: |
| 0 | 13 | Aliased | \((3,3)\) |
| 1 | 26 | Aliased, with \(-1\) eigenvalues | \((-227133,-227133)\) |
| 2 | 52 | Aliased | \((-918005,-1349)\) |
| 3 | 104 | Aliased | \((915307,-2745909)\) |
| 4 | 208 | Aliased | \((644456491,487024203)\) |
| 5 and later | 416 and later | Unaliased | \((-628456917,151382091)\) |

One can recover the fluxes from traces without knowing a basis or attaching physical labels to the lines. At \(N=416\), base all loops at the origin and set \(U=U_{12}\), \(V=U_{13}\), \(W=U_{34}\). The traces \(\operatorname{tr}U^k\) for \(1\le k\le5\), with \(\operatorname{tr}I=5\), determine the eigenvalue multiset by Newton's identities. Each field has four distinct anchor eigenvalues \(\lambda\) for \(U\), with multiplicities \(m_\lambda=1,1,1,2\) in some order. For \(X=V,W\) take the four traces \(\operatorname{tr}(U^kX)\) for \(0\le k\le3\). They are the moments
\[
\operatorname{tr}(U^kX)=\sum_\lambda \lambda^k
\operatorname{tr}(X|_{\ker(U-\lambda I)}).
\]
A four-node Vandermonde inverse gives the partial traces uniquely. In each case the partial trace divided by \(m_\lambda\) has modulus one. A sum of \(m_\lambda\) unit eigenvalues can have that modulus after division only if all the eigenvalues coincide. Thus the double eigenvalue introduces no pairing ambiguity. The code gives the unit-root exponents of each observable and checks the multiplicities and paired tuples. The other three faces are the identity in both fixed fields. The 13 exact complex trace readings therefore recover the full unordered signed multiset for these fields. Each powered or mixed word is a single concatenated based loop in \(R\). Individual traces of \(V\) and \(W\) alone would leave their line pairing unspecified.

A finite precision certificate is also possible. Extend the pure powers through \(k=9\), giving 17 complex traces in total. Let \(m=416^2\). Compare any two possible anchor multisets of five \(m\)-th roots. Their union has at most ten nodes. Distinct roots have chord distance at least \(2\sin(\pi/m)>4/m\). The Lagrange polynomial that reads off the multiplicity at one node has degree at most nine and coefficient \(\ell^1\) norm at most \((m/2)^9\). If each measured trace has absolute error \(<m^{-9}\), any two consistent exact sets of moments differ by \(<2m^{-9}\) per entry. The integer multiplicity differences then have absolute value \(<1\). With identical anchor nodes, the mixed traces similarly confine each partial trace difference to \(<2m^{-9}(m/2)^3<8/m^2\). To compare a true repeated root \(\zeta\) in an anchor group with another proposed multiset, rotate the difference by \(\bar\zeta\) and take its real part. Each different root costs at least \(\tfrac12(4/m)^2\). This rules out any different roots in the group. The bound is sufficient within the constant integral split model of the pair. The unwrapping step uses the prior coordinate flux bound \(\lvert c_{ij}\rvert\le72670\), or any strict bound below \(416^2/2\), and needs neither the energy nor identification with a named candidate.

With the marked orientation, \(F=-2\pi i c\) on each line and the tangent bundle of the flat torus is trivial. The spin Dirac index theorem gives the integral of \(\mathrm{ch}_2\), equal to \(\sum_\ell (c_{12}c_{34}-c_{13}c_{24}+c_{14}c_{23})_\ell\). Here only \(c_{12}c_{34}\) survives. For the index alone, the five pure powers and the four mixed traces with \(W\) suffice. The face pairing recovers the signs in this formula. A reversal of orientation reverses each index, and flavor duality preserves it. The same signed result holds for the physical metric \(G_0\) and for the oriented coordinate Euclidean metric. [Continuum sign and flat factors][pair]

## Spectral overlap on the same links

Use the original reference kernel \(H=\Gamma B\) with Wilson parameter \(1\) and bare mass \(-1\), where \(A_i=I-(T_i+T_i^*)/2\), \(S_i=(T_i-T_i^*)/(2i)\), and
\[
B=-I+\sum_i A_i+i\sum_i\gamma_i S_i,\qquad \Gamma=-\gamma_1\gamma_2\gamma_3\gamma_4 .
\]
If \(H\) is invertible, the index is \(-\tfrac12\operatorname{Tr}\operatorname{sgn}H\) in this convention. At \(N=13\) the archived result is \(+3\) on both fields. At \(N=26\) their full kernels coincide, so any index of this common kernel is shared. In the \(w\) block both fields still have exactly the low-flux reference links on the \(26\)-grid. Indeed their flux differences from the reference in the old coordinates are multiples of \(676\) on that line. The archived gapped subdivision of the low-flux reference gives \(+3\) for this block at \(N=26\). The other blocks may contribute to the total. For all \(N\le52\) the total chirality rank is at most \(10N^4=73116160\), so even a gapped overlap index cannot equal either continuum index. At \(N=104\) each \(w\)-line target already exceeds its chirality rank \(2N^4=233971712\) in magnitude. This latter obstruction concerns equality of line indices. [Low-flux rank-five proof][kernel]

A bound with coefficient four suffices to give a finite index at \(N=1664\). For any unitary shifts put \(e_{ij}=\lVert[T_i,T_j]\rVert\) and \(F_i=I-T_i\). The anticommutator satisfies the exact identity
\[
\begin{aligned}
A_iA_j+A_jA_i
&=\tfrac12(F_i^*A_jF_i+F_i A_j F_i^*)\\
&\quad + A_j-\tfrac12(T_i^*A_jT_i+T_iA_jT_i^*).
\end{aligned}
\]
The first term is positive semidefinite. The second has norm at most \(e_{ij}\), because \(\lVert[T_i,A_j]\rVert\le e_{ij}\) and the inverse-shift commutators have the same norms. Expanding \(B^*B\), the single-axis terms cancel using \(A_i^2+S_i^2=2A_i\). For each pair the remaining three terms \(\gamma_i\gamma_j[S_i,S_j]\), \(i\gamma_j[A_i,S_j]\), and \(i\gamma_i[A_j,S_i]\) each have norm at most \(e_{ij}\). This gives
\[
H^2\ \ge\ \bigl(1-4\sum_{i<j}e_{ij}\bigr)I .
\]
Apply the estimate within each invariant line. This uses the largest line sum of defects, with no summation over flavors. On a rectangular grid the Weyl angle is \(\theta_{ij}=-2\pi c_{ij}h_i h_j\) for spacings \(h_i,h_j\). Thus \(e_{ij}=2|\sin(\theta_{ij}/2)|\). At \(N=1664\) the largest \(\sum_{i<j}|c_{ij}|\) for either field is \(105461\), so
\[
1-4\sum_{i<j}e_{ij}\ \ge\ 1-\frac{8\pi\cdot105461}{1664^2}
\ >\ \frac{51321}{1211392}>\frac1{25}.
\]
All subsequent rectangles in the subdivision have \(|\theta_{ij}|<\pi\) and at most the same defect bounds. Between \(N=26\) and \(N=832\) inclusive each field has at least one centered face with \(|c_{\mathrm{centered}}|/M_N\ge1/16\). Its defect is at least \(1/4\) by concavity of sine. Therefore \(1664\) is the first **unaliased** dyadic grid certified by this bound. Apart from the \(w\) block at \(N=26\), the full-kernel gaps and total spectral indices at \(N=26,52,104,208,416,832\) remain undetermined here.

For equality of the spectral indices, use the archived one-axis subdivision with the improved bound. At each doubling \(i\), duplicate the transverse shifts and rotate the \(i\) shift as
\[
U_i(t)=
\begin{pmatrix}\cos(t)T_i&\sin(t)I\\
\sin(t)T_i&-\cos(t)I\end{pmatrix},
\qquad 0\le t\le\pi/2 .
\]
Rotation preserves the transverse commutator bounds. At \(t=0\) the duplicate has \(T_i=-I\) and hence \(\operatorname{Re}B\ge I\). The straight path from that \(B\) to \(I\) keeps it strictly accretive and preserves \(\Gamma\)-Hermiticity, so this duplicate has zero sign index. At \(t=\pi/2\) the shift swaps the two layers with \(T_i\) on one off-diagonal entry. Sliding the odd-layer \(T_j\) to \(e^{i\theta_{ij}/2}T_j\) changes the cross-axis commutator norm to the maximum of \(|e^{is\theta_{ij}}-1|\) and \(|e^{is\theta_{ij}}-e^{i\theta_{ij}}|\), \(0\le s\le1/2\). Because \(|\theta_{ij}|<\pi\), this never exceeds the coarse defect. Transverse defects stay fixed. Trivializing the odd layer by transport along the half \(i\) edge gives precisely that half-face phase and the doubled shifts of the same smooth connection, including seams. The overlap sign trace is therefore constant under each doubling. [Subdivision with the periodic transition functions][kernel]

The fine endpoint uses the finite-torus theorem of Adams, equations (5), (15)–(18). The lattice transcript is actual parallel transport of a fixed smooth connection on the unit oriented coordinate Euclidean torus. The two backgrounds are unaltered during their own subdivision, along nested integer-period grids. The curvature and transitions of the flavor part of \(R\) are traceless and determinant one, respectively, since the five flavor lines sum to zero in flux and the source flavor potentials sum to zero. For the theorem one can set the common flat hypercharge and spin phases to zero along a continuous path. This leaves every commutator bound fixed and preserves the index. The theorem then applies with periodic spin and a smooth \(SU(5)\) connection, with the dual flavor representation realized by its conjugate \(SU(5)\) matrices. In the anti-Hermitian Clifford convention of Adams take the Dirac matrices \(-i\gamma_i\), with positive chirality \(\Gamma\). The forward pullback of the connection is \(W_i^{-1}\) and \(r=m_0=1\), so the finite sign trace in the theorem uses this same kernel and sign. At that mass the theorem's coefficient is \(+1\), with continuum charge \(-\int\operatorname{tr}(F\wedge F)/(8\pi^2)\). The theorem provides an eventual fine threshold for each fixed connection. The explicit gapped path transports the resulting integer back to \(N=1664\). Hence the physical fixed phases have indices \((-628456917,151382091)\) there and on all later dyadic grids. The conclusion also holds for a common mass shift \(|s|\le1/5\) about \(-1\) by the norm bound on \(s\Gamma\). No matrix diagonalization is used. [Adams, finite-torus continuum limit][adams]

## Scope for the four questions

The fixed-pair sharp thresholds concern position-space four-axis links. The prior shifted-thirteen-grid result concerned a bounded-range Bloch Fourier inverse in momentum space. The earlier Wilson-flux result established an index residue for finite data and used adjustable flat terms in its general alias construction. The equal-action construction quantifies over a new pair for each finite mesh. The result here follows the same two fields along refinements. The earlier complementary-loop result uses a curvature and derivative bound for approximate index integration, including irreducible fields. The trace inversion here instead uses exact constant split holonomy and tracks the repeated eigenspace. The \(+3\) result for the native graph and the original positive mass gap remain as given by their separate proofs. [Shifted Bloch grid][shifted] · [Finite flux residue][residue] · [Complementary loop proof][mixed] · [Native-grid mass gap][mass]

For Q2, an original coarse-link \(+3\) is compatible with both archived continuum indices. Sufficient position-space resolution and the specified four-axis regulator can distinguish them. A selector still needs a mechanism from the microscopic action that fixes the allowed bundle or a physical curvature sector and controls its regulator, matter content and interacting chiral measure. The equal-action stationary pair and its refined indices do not produce a choice of three generations. For Q3 the construction supplies no Higgs vertex, Yukawa spectrum or mixing prediction. For Q1 it supplies no gauge running, matching or proton-decay result. For Q4 it supplies no Lorentzian gravitational or normalization result. The common-action score remains \(0/4\). [Original four questions][four]

## Replay

Run the standard-library certificate with Python 3 and assertions enabled from the replay directory. It verifies the pinned witness hash, changes coordinates in the prescribed representation, checks the exact seam and flat-turn congruences, evaluates rational cosine bounds, and reproduces the multiset and gap certificates.

~~~sh
python3 -B ch39-fixed-lift-dyadic-wilson.py > recomputed.json
cmp ch39-fixed-lift-dyadic-wilson.json recomputed.json
~~~

[Replay program](ch39-fixed-lift-dyadic-wilson.py) · [Certificate](ch39-fixed-lift-dyadic-wilson.json) · [Replay archive](../ch39-omega-math-replay.zip)

[pair]: https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-equal-action-fermion-gap.md
[kernel]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-rank-five-lattice-chiral-three-index.md
[shifted]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-shifted-thirteen-grid-tomography.md
[residue]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-finite-flux-index-residue.md
[mixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/3c35a9a027b34b2b467104ca9e9f78796a0eb8e7/experiments/ch39-omega-research/replay/ch39-mixed-plaquette-index.md
[adams]: https://arxiv.org/pdf/hep-lat/0009026v2
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
