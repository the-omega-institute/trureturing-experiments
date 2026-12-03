# The charged shell determines the prime-19 return operator

The same Hermitian hopping matrix that produces the five raw cubic returns determines the neutral Dirichlet matrix in the fixed site basis with the pole clamped. Its entrywise conductances are recovered from the second time derivative of charged site populations. A coherent experiment with the reconstructed matrix and the common clock then measures a return probability that depends on \(\cos(\gamma\log 19)\). At a sixth-coordinate absolute error of at most \(0.08965818802599\), the six-coordinate observation identifies the named reference zero among all positive ordinates up to \(300{,}000{,}000{,}000\). This is a written finite-model proof with exact algebra and directed interval checks.

## From charged populations to the Dirichlet matrix

Fix \(\gamma\) and a Hermitian matrix \(H=H(\gamma)\) in the site basis. Set \(Df=\operatorname{diag}f\), an isometry into Hilbert–Schmidt space, with adjoint \(D^*\) extracting the diagonal. With \(\operatorname{ad}_H X=[H,X]\), one has

$$
[H,Df]_{ij}=H_{ij}(f_j-f_i),\qquad
Lf=\tfrac12 D^*\operatorname{ad}_H^2 Df,\qquad
(Lf)_i=\sum_{j\ne i}|H_{ij}|^2(f_i-f_j).
$$

The factor \(1/2\) cancels the two terms in the diagonal double commutator. Since \(\operatorname{ad}_H\) is self-adjoint in Hilbert–Schmidt space, \(\langle f,Lf\rangle=\tfrac12\|[H,Df]\|_{\rm HS}^2\ge0\). Diagonal entries of \(H\) drop out, and the construction is invariant under sitewise rephasing. Let \(E\) extend an interior vector by zero at the pole \(o\). The Dirichlet matrix \(B=E^*LE\) retains the load \(|H_{io}|^2\) in row \(i\). Deleting the pole from \(H\) before taking the commutators drops exactly those loads.

At fixed \(\gamma\), prepare site \(j\), evolve by \(e^{-itH}\) and measure site \(i\). The resulting column-stochastic and row-stochastic population matrix satisfies

$$
M_{ij}(t)=|(e^{-itH})_{ij}|^2,\qquad
M(t)=D^*e^{-it\operatorname{ad}_H}D=I-t^2 L+O(t^3).
$$

Thus \(-M''(0)/2=L\), in units where the evolution is \(e^{-itH}\). The Markov generator on the full site set is \(-L\). For \(\tau\ge0\), \(M(\sqrt{\tau/N})^N\to e^{-\tau L}\) with a new population preparation or dephasing between steps. Compressing each step to the interior gives \(e^{-\tau B}\), a population evolution with loss at the pole. The coherent test instead uses the normalized site state \(e_s\), the unitary \(B^{i\gamma}=e^{i\gamma\log B}\), and detection at \(s\). The time \(t\) in the population derivative is varied at fixed \(\gamma\). The coherent protocol supplies the same \(\gamma\) that sets the charged arcs and preserves the relative phase in \(e_s\).

## The two input conventions

**Raw census.** The fixed census's direct matrix uses the source's ascending Berry hops, including the chord-200 sign, and the two phases \(e^{i\gamma(\theta_d-\theta_{244})}\) for \(d=724,804\). This is the positive hopping sign, zero diagonal and unit modulus on every hop, with the reverse entry set by conjugation. The five readouts are \((H^3)_{ii}\) at native sites \(0,6,9,11,14\). The same full matrix yields \(L\) with off-diagonal entries \(-1\) wherever a hop occurs. The neutral calculation takes no second edge table. [Census construction](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-polygon-zero-alias-scan.py#L193-L206) · [Native phases and signed Berry factors](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)

Each interior site has one unit pole load, so the reconstructed \(B\) is \(I\) plus the positive semidefinite interior Laplacian. The constant vector \(\mathbf1\) has eigenvalue \(1\). At native site \(s=6\), with coordinates \((13,13,23)\), row and column \(s\) have diagonal \(18\) and all off-diagonals \(-1\). Thus \(Be_s=19e_s-\mathbf1\) and \(B(18e_s-\mathbf1)=19(18e_s-\mathbf1)\). Orthogonal decomposition of \(e_s\) gives the weights \(1/18\) and \(17/18\). The resulting amplitude and probability are

$$
\langle e_s,B^{i\gamma}e_s\rangle=\frac{1+17e^{i\gamma\log19}}{18},
\qquad
P_s(\gamma)=\frac{145+17\cos(\gamma\log19)}{162}.
$$

On \(e_s\), a local coherent implementation is \(e^{i\gamma(\log19)(B-I)/18}\), since its two supported eigenvalues give the same phases. This uses the site choice, Dirichlet boundary, and common clock conversion of the fixed grounded experiment. [Grounded experiment](https://github.com/the-omega-institute/trureturing-experiments/blob/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/standalone/ch39-grounded-site-return/README.md)

**Softened flavor law.** The fixed flavor source uses magnetic Laplacians with weighted degree diagonals, negative hopping signs and charges \(q=-4,2\). Its only off-diagonal amplitude changes are pole spokes from native pole \(14\) to \(0,3,4\), each with modulus \(1-\delta\). Here \(a=(23/25)2^{-20}\), \(b=1823/60\), and \(\delta=a/(\gamma^2+b)\). Squaring the moduli and then clamping gives

$$
B_{\rm soft}=B-rQ,\qquad r=2\delta-\delta^2,\qquad
Q=\sum_{i\in\{0,3,4\}} |i\rangle\langle i|.
$$

The raw census uses its own unsoftened five cubics. The comparison below bounds the change of the sixth readout alone. [Softened primary source](https://github.com/the-omega-institute/trureturing-experiments/blob/ab1b74d61c9b273ca38d062d3972a1902b4694a5/experiments/ch39-omega-research/standalone/ch39-first-clock-power/replay.py)

Since \(B\ge I\), both matrices are bounded below by \((1-r)I=(1-\delta)^2I\). For positive matrices \(A,C\ge m I\), the resolvent representation of \(\log\) gives

$$
\|\log A-\log C\|\le\|A-C\|\int_0^\infty(m+u)^{-2}\,du
=\|A-C\|/m .
$$

Duhamel's formula for the two unitary exponentials bounds \(\|B_{\rm soft}^{i\gamma}-B^{i\gamma}\|\) by \(|\gamma|r/(1-r)\). Both return amplitudes have modulus at most one, so the probability error is at most \(2|\gamma|r/(1-r)\). For all real \(\gamma\), use \(r\le 2\delta\), \(1-r\ge (1-a/b)^2\) and \(|\gamma|/(\gamma^2+b)\le1/(2\sqrt b)\) to bound the error by \(2a/(\sqrt b(1-a/b)^2)<3.2\times10^{-7}\).

## Certified separation in the raw census

| Positive zero ordinal, counted with multiplicity | Raw sixth probability | Bound on the soft unitary change | Bound on the soft sixth probability change |
| --- | --- | --- | --- |
| 2,852,211,511 | \(0.802458622566674\) rounded | \(<1.752\times10^{-15}\) | \(<3.503\times10^{-15}\) |
| 766,838,725,799 | \(0.981774998618665\) rounded | \(<8.457\times10^{-18}\) | \(<1.692\times10^{-17}\) |

The directed replay checks both adjacent dyadic zero brackets, both charged cubic matrices, and the grounded site weights. The raw cubic sup distance is below \(1.9122030\times10^{-5}\), so the two closed five-coordinate boxes with absolute tolerance \(10^{-5}\) intersect. The published lower-height exclusion and 1,196-strip continuation supply the finite domain and exclude every other alias of the reference. Their evidence includes the continuation's frozen critical-line input and archived count and interval receipts. [Lower-height exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-raw-moment-zero-id.md) · [Continuation and its verification scope](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)

The raw sixth-coordinate gap exceeds \(0.17931637605199127\). Its sharp common closed error radius for first contact lies in \([0.08965818802599563,0.08965818802599568]\). After allowing the softened sixth generator, the gap still exceeds \(0.17931637605198775\). At common absolute radius \(0.08965818802599\) the softened sixth intervals have a strict separation greater than \(7.75\times10^{-15}\). The threshold \(0.89211681059267\) works for both conventions with the raw first five coordinates. These bounds apply to uniqueness of the named reference in the finite census. [Directed certificate](certificate.json)

## Replay

Use Python 3.12, python-flint 0.9.0 and FLINT 3.6.0. Place the following pinned files in a directory called `inputs`, using the names in the list.

- `ch39-arc-relative-determinant.py`. [Native raw matrix input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py)
- `ch39-shell-zero-alias-height-300b.json`. [Continuation certificate](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json)
- `ch39-raw-moment-zero-id.json`. [Lower-height certificate](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-raw-moment-zero-id.json)
- `ch39-grounded-site-return.json`. [Grounded certificate, saved under this name](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/25d395cd3faf22201aeae71fa98057a7de286c45/experiments/ch39-omega-research/standalone/ch39-grounded-site-return/certificate.json)
- `ch39-first-clock-power.py`. [Softened source, saved under this name](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ab1b74d61c9b273ca38d062d3972a1902b4694a5/experiments/ch39-omega-research/standalone/ch39-first-clock-power/replay.py)

~~~sh
python3 -B replay.py --inputs inputs | diff - certificate.json
~~~

The replay checks all five digests, reconstructs the full \(L\) and grounded \(B\), computes the independent population Taylor coefficient, tests early clamping, and verifies the exact squared softened conductances over the source's rational coefficient field. It independently checks the two witnesses and imports the other-ordinal exclusion from the published census. The compact certificate records interval endpoints in units of \(10^{-32}\) where indicated. Intervals for error-bound expressions enclose the algebraic bounds, while the softened gap and radius expressions give conservative lower limits.

The common charged input now fixes the neutral matrix without fitted edge weights. A microscopic action would still have to supply the preparation basis, grounding, coherent neutral evolution and shared clock, and select the reference ordinate dynamically. The gauge and Higgs thresholds, three chiral families, Yukawa and baryon selection rules, and continuum gravity and vacuum scale remain open for that common action.
