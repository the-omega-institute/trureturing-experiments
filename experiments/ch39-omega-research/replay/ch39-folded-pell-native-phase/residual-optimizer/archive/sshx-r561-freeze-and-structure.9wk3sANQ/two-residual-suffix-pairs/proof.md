# Weak-hit obstruction for the two residual Pell suffix pairs

Under the archived inclusive localization at the full accepted depth-tail crossing \(\tau\), the `2322…` pair contains no native weak hit at any depth \(d\ge74\). The `1322…` pair is excluded at depths 74–83. At each higher depth a weak hit must have one of the 18 preceding nine-row contexts in the receipt and satisfy \(|\log R_w-\log R_{*,L}(\tau)|<2.9\cdot10^{-47}\), where \(R_{*,L}\) maximizes the original comparator \(L\). [Exact receipt](residual-receipt.json)

## Weak-hit premises

Use the Pell seed \((R,s^2,t,h)=(3/4,0,0,0)\), one strength per chronological word and root tag 0. Let \(T=196/25\). For a putative weak hit \(H_w(\tau)\ge T\), the endpoint audit uses the matched finite guide at the same terminal log ratio \(x=\log R_w(\tau)\) and an earlier strength \(\alpha<\tau\). With \(e(\eta)=\eta/(2-\eta)\) the strict guide premise follows even at equality:
\[
F_w(\alpha,x)\ge\log H_w(\tau)+\tfrac25(e(\tau)-e(\alpha))>\log T .
\]
The signed localization discards only strictly negative uppers, uses a closed ratio interval and finishes splitting by length 73. The resulting implication applies with any older prefix. The replay pins these premises and the 56-of-58 archive by byte hash. It inherits the crossing, invariant box, matched score transfer, exact-tag tail admission and curvature. [Inclusive endpoint proof](../../sshx-r547-rooted-bound-and-layer-cuts.V3UFkQuh/depth119-to-122-endpoint/PROOF.md) · [56-of-58 archive](../../sshx-r560-real-gap.Mix1LIfX/all-depth-frontier-invariant/proof.md)

Let \(S_1,S_2\) be the literal even orientations beginning `1322` and `2322`. Both end at tag 4. At odd physical depth exchange rows 1 and 2 in the suffix and preceding context to obtain the tag-10 orientation. The chart exchange preserves \(R,s^2,t,H\) and flips \(h\), so direct seed checks in the displayed orientation also certify the reflected trajectories.

## An exact comparator witness

The new left-infinite profile \(P\) has period `31` and ending `31132231`\(S_1\). Its period fixes tag 0 and the ending sends 0 to 4. In the exchange, root row 2 reaches tag 2, the period `32` fixes tag 2, and the exchanged ending sends 2 to 10. Every finite suffix thus has the corresponding accepting preimage. Exact-tag tail admission gives \(H_P(\tau,R)\le T\) at each positive \(R\).

The original pure 424-row guide brackets the inherited ratio window \(J^+\) at its two inlets throughout the strength bracket. At matched terminal ratio the backward secant pullback encloses the candidate's squared-score difference from the pure guide. The replay adds the archive's weighted transfer error in both directions to compare with \(L\). For the entire invariant inlet box before the new ending, the lower bound on the candidate score minus \(H_L\) is
\[
C=363922743837628/10^{100}.
\]
It applies to \(P\) by taking rooted approximants at ratios inside \(J^+\). Continuity supplies the two endpoints. Consequently \(H_L(\tau,R)\le T-C\) on \(J^+\).

## Exclusion and ratio bound

A context whose signed upper bound is strictly below \(C\) excludes every older prefix at the crossing. For \(S_2\) the largest upper with one preceding row is \(347965344695848/10^{100}<C\). Direct propagation from the seed excludes the bare length-74 word over the full strength bracket.

For \(S_1\), prepend each of rows 1, 2 and 3 to every surviving context, up to nine rows. Keep all contexts with upper at least \(C\). At each tested depth the replay evaluates the remaining whole words directly from the seed. Their terminal interval is disjoint from \(J^+\) or their strict score upper is below \(T\). The 18 contexts at length nine are necessary at any greater depth. The uniform upper signed margin on that layer is \(U=363922753451173/10^{100}\). All comparisons use \(J^+\).

The archived guide slope signs and optimizer transfer put \(x_L=\log R_{*,L}(\tau)\) inside \(\log J^+\). For \(x=\log R_w\), strong curvature and \(H_L(\tau,R_{*,L})\le T-C\) give
\[
T-U\le(T-C)\exp[-3(x-x_L)^2/20]
\quad\Longrightarrow\quad
(x-x_L)^2\le \frac{20(U-C)}{3(T-U)}<(2.9\cdot10^{-47})^2 .
\]
The last bound follows from \(\exp(y)\ge1+y\). The replay rechecks the guide slopes and uses the original optimizer enclosure \([r_-,r_+]\) with its full strength uncertainty. For \(\delta=2.9\cdot10^{-47}\) it rounds \(r_-(1-\delta)\) and \(r_+/(1-\delta)\) outward to obtain a closed terminal interval \([J_-,J_+]\). With \(g=(1-e)^{-1}\), \(q_0=g/(1-\eta)\), actual center count \(K\), and chronological side product \(F_w=\prod_i(1+\sigma_i e h_{i-1})\), the necessary product comparison is \(J_-q_0^K\le(3/4)g^dF_w\le J_+q_0^K\).

## Steering at fixed strength

The landed root loops \(D=31,\ W_m=32(31)^m,\ W_{m+1},\ G=21\) steer into the narrowed window for any surviving \(S_1\) context at every sufficiently large compatible depth. They also steer into the old refined window for \(S_2\), so this excluded pair can attain the old ratio condition at unbounded depths. Each physical continuation has at most 84 rows including any one-row connector needed for parity.

Use an inner target with multiplicative radius \(\epsilon=10^{-48}\). In the archived amplification argument the growing run exits at ratio at most \(2(5/4)^{84}\), and its backward ratios decay by \(10/11\) per row. At backward distances at least 280 the sum of the transverse ratio sensitivities \(b_i\) is below one. The remaining at most 363 rows contribute factors bounded by \(236/225\), so the full amplification is below \(2^{30}\). The replay checks these bounds and containment of the rational inner targets.

The inverse margin exceeds \(\epsilon/((1+\epsilon)2^{30})\), and \(0<\Delta_{22}<10/500^{22}\) fits inside it. For a prescribed depth let \(S=(d-|v|)/2\) for continuation \(v\), \(H=2m+4\), \(B'=B+B_m+B_{m+1}<0\), and let \(N\) be nearest to \(AS/(AH-B')\) with \(A>0\) the growing drift. Set \(\ell=S-HN\). The three shrinking counts \((N+a,N+a,N-a)\) preserve \(HN\) pairs and centers. Rounding the inverse inlet mismatch in units of \(\Delta_m\) chooses bounded \(a\) with phase error at most \(\Delta_m/2\). The counts grow together and the inherited transient errors vanish. The same argument steers an inner target centered at the actual \(R_{*,L}(\tau)\), within the strict log radius. Whether any remaining finite word attains the required score stays open. [Archived steering proof](<../../8453-depth124-closure-root.qOFUI7LW/relocated delivery/experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/asymptotic.md>)

Verify the receipt with Python assertions enabled.

```sh
set -o pipefail
python3 -B replay_residual.py | cmp - residual-receipt.json
```
