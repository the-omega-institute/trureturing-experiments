# Softened pole spokes on the grounded prime family

The three softened spokes of the charged nineteen-site shell give a rank-one correction on the fixed neutral family with levels \(11,17,19\). Its sole nonzero eigenvalue is \(-8(2\delta-\delta^2)/15\). The level-17 vector is a common eigenvector of the full grounded matrices and has zero correction for every spectral function. The proof uses the integer shell and the published charge law. The zero heights and the locking-scale comparison have directed numerical certificates. [Charged reconstruction][charged] · [Grounded free family][family] · [Certificate](certificate.json)

## Charged transport and grounding

Use zero-based native site order. The pole is \(o=(17,17,17)\) at site \(14\). Its softened neighbors are \(O=(0,3,4)\) with coordinates \((1,5,29),(5,29,1),(29,1,5)\), rotated in that order by \(R(x,y,z)=(y,z,x)\). The signed pole gauge uses Berry transport from the oriented edge, including the sign on squared chord \(200\). On ascending addresses, the \(724\) and \(804\) chords carry phases \(e^{i\gamma(\theta_d-\theta_{244})}\), where \(\theta_d=\arccos(1-d/1734)\). The reverse edges carry conjugates. The raw census uses positive unit-amplitude hopping and extracts five cubic diagonal entries. The softened magnetic Laplacians use negative hopping, weighted degree diagonals and the oriented unit links to powers \(q=-4,2\). Each softened spoke has squared chord \(544\), unit Berry transport in this pole gauge, and zero clock exponent. The replay verifies that \(R\) preserves the oriented phase pairs, clock exponents and softening mask on all edges. [Charged reconstruction][charged] · [Signed link and charge conventions][clock] · [Coordinate rotation check][triplet]

For a Hermitian charged matrix \(H\), set \(\mathcal D f=\operatorname{diag}(f)\). Then \(\tfrac12\mathcal D^*[H,[H,\mathcal D f]]\) is the neutral graph Laplacian with conductance \(|H_{ij}|^2\). The commutator removes the diagonal of \(H\), and the squared modulus removes the hopping sign and the unit transport phases. Sitewise unitary rephasing leaves the conductances unchanged. The Dirichlet matrix is the interior principal submatrix of the neutral Laplacian, so the pole load remains in each interior degree. Replacing the three spoke amplitudes by \(1-\delta\) changes the squared conductance and the corresponding interior diagonal entries by \(-\varepsilon\). Thus
\[
B_\delta=B-\varepsilon D_O,\qquad
D_O=\sum_{i\in O}|i\rangle\langle i|,\qquad
\varepsilon=2\delta-\delta^2,\qquad
\delta(\gamma)=\frac{(23/25)2^{-20}}{\gamma^2+1823/60}.
\]
The three native indices precede the removed pole and equal their compact interior indices. The neutral basis consists of site populations. Changing the orthonormal family frame conjugates the compression and preserves its rank, eigenvalues and trace. [Double-commutator derivation][charged]

## Exact compression and the invariant line

Let \(u_j\) be the pinned integer \(R\)-fixed vector at eigenvalue \(j\in\{11,17,19\}\) with the certified signs and squared norms \(6,6,90\). Put \(e_j=u_j/\|u_j\|\), \(E=(e_{11},e_{17},e_{19})\), \(P=EE^*\), and \(\Lambda=E^*BE=\operatorname{diag}(11,17,19)\). The replay verifies \(Bu_j=ju_j\), \(Ru_j=u_j\), orthogonality, and the row \((1,0,1)\) of the integer frame at each affected site. Consequently
\[
K=E^*D_OE
=3aa^*,\qquad a=(1/\sqrt{6},0,1/\sqrt{90})^{\mathsf T},\qquad
K=\tfrac8{15}ww^*,\quad w=(\sqrt{15},0,1)^{\mathsf T}/4 .
\]
It follows that \(E^*(B_\delta-B)E=-\varepsilon K\) has rank one for nonzero \(\varepsilon\), and \(\operatorname{tr}(P(B_\delta-B)P)/3=-8\varepsilon/45\). Reflections that exchange the two outer cyclic orbits cease to preserve the neutral deformation for nonzero \(\varepsilon\). The charged \(C_3\) and the \(C_3\)-fixed family still apply. [Fixed integer frame][family-data]

Since \(D_Oe_{17}=0\), both full matrices act on \(e_{17}\) by \(17\). Self-adjointness makes this a common reducing line. For any function defined on the union of the two finite spectra, including a complex function, both spectral operators act on that line by \(f(17)\). Therefore \(E^*[f(B_\delta)-f(B)]E\) has zero row and column at level \(17\). This holds for all real \(\varepsilon\) in the algebraic deformation. It gives an exact zero of the correction. The full level remains \(17\).

For \(f(t)=t^2\), using \(D_O^2=D_O\) and \(BE=E\Lambda\) gives
\[
E^*(B_\delta^2-B^2)E=-\varepsilon(\Lambda K+K\Lambda)+\varepsilon^2K .
\]
On the \((11,19)\) block its determinant is \(-\varepsilon^2(19-11)^2K_{11,11}K_{19,19}=-16\varepsilon^2/15\), since \(K_{11,19}^2=K_{11,11}K_{19,19}\), \(K_{11,11}=1/2\), and \(K_{19,19}=1/30\). The square-function correction has rank two whenever \(\varepsilon\ne0\). The general rank bound of two is sharp.

The earlier four-site charged Gram compression uses the same spokes. Its first-moment correction is \(-3\delta F^*|o\rangle\langle o|F\), because only the pole degree changes inside its retained block. The neutral result here takes the charge-to-population map before grounding, then uses the \(11,17,19\) frame. The published spin-one clock spurions use skew generators and their words, and the \(SU(5)\) adjoint spurion acts on the gauge representation. [Prior charged first moment][clock] · [Family clock spurions][spurions] · [Gauge adjoint spurion][adjoint]

## Actual zeros and the conditional mass scale

The two ordinals are the fixed reference and alias of the raw five-cubic census. The replay recomputes the zero counts at the adjacent dyadic endpoints, reconstructs the charged population operator, and checks the five raw cubic enclosures. It evaluates \(E_3(u)\) in the original short-chord locking model, with \(u=1-[2(\gamma^2+1/4)]^{-1}\), and applies the published one-loop central inputs with the \(g_5=g_{10}\) benchmark. Both \(v_{\mathrm{lock}}\) values lie in \([760578745021003.05569603,760578745021003.05569605]\) GeV. [Cubic response][cubic] · [Benchmark matching][matching] · [Directed intervals](certificate.json)

| Positive zero ordinal | Enclosure for \(\delta\) | \(v_{\mathrm{lock}}\sqrt{\delta}\) in GeV | \(\tfrac8{45}\varepsilon v_{\mathrm{lock}}^2\) in \(\mathrm{GeV}^2\) |
| --- | --- | --- | --- |
| \(2{,}852{,}211{,}511\) | \([8.740834590820,8.740834590821]\times10^{-25}\) | \([711.0835558077,711.0835558078]\) | \([179783.0482987,179783.0482988]\) |
| \(766{,}838{,}725{,}799\) | \([2.037809032865,2.037809032866]\times10^{-29}\) | \([3.433412042156,3.433412042157]\) | \([4.191402044879,4.191402044880]\) |

If the coefficient of \(+h_W^\dagger h_W\) in the weak scalar potential were \(v_{\mathrm{lock}}^2\operatorname{tr}(P(B_\delta-B)P)/3\), it would be the negative of the last column. The \(1/3\) comes from averaging the three neutral lines. Identifying this average with a Higgs coefficient requires an interaction and canonical field normalization. If both physical left mass Gram matrices were built solely from compressions of spectral functions of these neutral matrices on the common frame, they would share the reducing \(17\) line. Their commutator would lie in a traceless \(2\times2\) block, with zero determinant and cubic trace. For nondegenerate masses this implies zero CKM Jarlskog invariant. For degenerate masses the same commutator invariants vanish. [Original flavor criterion][questions]

The weak-doublet spin-one term in the fixed \(SU(5)\times SU(10)\) locking action arises from the canonical gauge kinetic coupling and the massive-vector Hessian. In Landau gauge and \(\overline{\mathrm{MS}}\) at \(\mu=v_{\mathrm{lock}}\), reevaluating it gives \(0.4360588661709\le\Delta_V m_{h,W}^2/v_{\mathrm{lock}}^2\le0.4360588661710\) at each ordinal. The formula has no dependence on the spoke deformation at fixed locking gauge parameters. The positive term exceeds the conditional negative shifts in magnitude by factors above \(1.40\times10^{24}\) and \(6.01\times10^{28}\), respectively. A small renormalized coefficient requires the finite high-side coefficient and remaining thresholds to offset the spin-one term in this matching convention. Radiative stability requires a symmetry or dynamical relation controlling the full matching and running. [Vector matching and scale dependence][vector]

## Scope against the four original questions

1. **Gauge unification, Higgs and electroweak scale.** The shell gives a small dimensionless parameter and a conditional comparison in GeV. The shared partition function still needs to yield the gauge thresholds and two-loop crossing, the renormalized scalar two-point function, a stable Higgs potential and \(v_{\mathrm{EW}}/M_P\).
2. **Three chiral generations.** The result uses the previously selected neutral three-line space. The microscopic action still needs to select the light family space, force the interacting chiral count, and construct its gauge-consistent Weyl measure.
3. **Flavor and proton stability.** The exact neutral correction constrains a spectral flavor mechanism. The common action still needs sector-dependent, canonically normalized Higgs vertices and weak currents, the quark and lepton spectra and mixing, and a determination of the baryon-violating operator or a protecting selection rule.
4. **Gravity and dark energy.** The calculation uses finite shell operators. The same action still needs a four-dimensional Lorentzian spin-two limit, normalized \(G_N\), and a radiatively stable vacuum energy.

The same-action, zero-fit tally remains \(0/4\). [Original four questions][questions] · [Research map](../../README.md#统一问题研究图谱)

## Replay

Use Python 3.12, python-flint 0.9.0 with FLINT 3.6.0, and SymPy 1.14.0. With assertions enabled, run

~~~sh
python3 -B replay.py | diff - certificate.json
~~~

The program checks SHA-256 for all nine fixed inputs before loading them. The PINS table gives their URLs, digests and local names. Supply the same files using --pins DIRECTORY for offline reproduction. The broad census exclusion and the finite zero-window selection of \(11,17,19\) are upstream results. [Replay](replay.py) · [Certificate](certificate.json)

[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e/experiments/ch39-omega-research/standalone/ch39-charged-origin-of-prime-readout/README.md
[family]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[family-data]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
[clock]: https://github.com/the-omega-institute/trureturing-experiments/blob/ab1b74d61c9b273ca38d062d3972a1902b4694a5/experiments/ch39-omega-research/standalone/ch39-first-clock-power/README.md
[triplet]: https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.md
[spurions]: https://github.com/the-omega-institute/trureturing-experiments/blob/b0ad5e756167bdccf9670916d32b80f50c5a932c/experiments/ch39-omega-research/replay/ch39-shell-family-spurions.py
[adjoint]: https://github.com/the-omega-institute/trureturing-experiments/blob/a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e/experiments/ch39-omega-research/replay/ch39-weak-plane-unified-action.py
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[matching]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[vector]: https://github.com/the-omega-institute/trureturing-experiments/blob/6fcfbb4c4b64a41eb9421ddd207ad6bda2eff96c/experiments/ch39-omega-research/standalone/ch39-locking-vector-doublet-threshold/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/README.md#sec-ou-0-1
