# A single-site return separates the five-readout alias

At the pole-grounded, neutral Behrend shell, prepare a unit excitation at \((13,13,23)\), evolve for the shell clock parameter, and detect whether the excitation returns to that site. The return probability is

$$
P_s(\gamma)=|\langle s|B^{i\gamma}|s\rangle|^2
=\frac{145+17\cos(\gamma\log19)}{162}.
$$

At the two actual positive zeta-zero ordinals in the published five-readout ambiguity, this gives \(0.80245862\) and \(0.98177500\). With the five original absolute tolerances \(10^{-5}\), the sixth readout restores uniqueness **for the named reference ordinal** throughout \(0<\gamma\le300{,}000{,}000{,}000\), provided the total absolute error of the sixth readout is at most \(0.08965818802599\). This is a written finite-model proof, with exact integer graph checks and directed Arb enclosures for the two witnesses. [Published ambiguity census](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)

## Graph and exact site support

The graph has the 19 nonnegative integer triples of squared norm \(867\) as vertices and an edge for each positive squared chord at most \(804\). Its unique point fixed by coordinate permutations is the pole \(o=(17,17,17)\), adjacent to every other vertex. Clamp \(f_o=0\) in the neutral unit-weight Dirichlet energy \(\sum_{\{i,j\}}|f_i-f_j|^2\). Each edge to the pole contributes \(|f_i|^2\), so the grounded matrix is \(B=I+L(G')\) on the 18 interior sites, where \(G'\) is the induced interior graph. In particular \(B\) is positive definite. The three universal interior sites make \(G'\) connected, so eigenvalue \(1\) has the single constant eigenvector. The published band-coherence result derives the same endpoints and their relative phase. [Native graph definition](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py) · [Grounded band-coherence proof](https://github.com/the-omega-institute/trureturing-experiments/blob/3da0cdd1bae6a9fa8b22a26157d44e252791d3ca/experiments/ch39-omega-research/replay/ch39-pole-dirichlet-prime.md)

Let \(L_C\) be the Laplacian of the complement of \(G'\), and \(J\) the all-ones matrix. Complete-graph Laplacians give \(B=19I-J-L_C\). Exact chord enumeration gives 36 complement edges and component sizes \(1,1,1,15\). The singletons are the universal sites. They are \((13,13,23),(13,23,13),(23,13,13)\), respectively sites \(6,7,8\) in the published ordering and \(8,9,14\) in a global zero-based lexicographic sort. Thus the raw detector labelled 6 is a valid location for the neutral probe. Globally sorted site 6 is \((11,11,25)\), in the 15-site component.

Let \(A\) average over each complement component. The kernel of \(L_C\) consists of vectors constant on each component, so \(A\) projects onto it. The one-dimensional bottom projector is \(P_1=J/18\). On the constant-orthogonal space, \(B=19I-L_C\), so the top eigenvalue is \(19\), its projector is \(P_{19}=A-J/18\) and its multiplicity is three. The remaining spectral projector is \(I-A\), of rank 14. For a singleton \(s\), \(A|s\rangle=|s\rangle\) and the mutually orthogonal pieces \(P_1|s\rangle\) and \(P_{19}|s\rangle\) have squared norms \(1/18\) and \(17/18\). For every site in the 15-site component the three weights are \(1/18,\ 1/90,\ 14/15\). This proves that two-level support is exact and occurs at precisely the three universal sites.

At a universal site, spectral calculus gives the amplitude \(1/18+(17/18)e^{i\gamma\log19}\). Squaring its modulus gives the return formula. A common positive scale on \(B\) contributes only a global phase to the amplitude.

## Two actual zeros and the error radius

The ordinal \(n_*=2{,}852{,}211{,}511\) is the reference, and \(n_a=766{,}838{,}725{,}799\) is its sole additional five-readout alias at the specified tolerance and height ceiling. The finite census combines the lower-height exclusion with the continuation's published strip receipts and their stated critical-line and numerical inputs. The replay here redoes both actual zero brackets and both \(19\times19\) raw cubic matrices. It uses the published census for the exclusion of every other ordinal. [Lower-height exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-raw-moment-zero-id.md) · [Continuation evidence and scope](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)

| Counted ordinal | Bracket \((l,l+1]\cdot2^{-52}\) starts at integer \(l\) | Enclosure of \(P_s\) |
| ---: | ---: | --- |
| 2,852,211,511 | 4512085085374660267600152 | \([0.8024586225666737,\,0.8024586225666738]\) |
| 766,838,725,799 | 934484258580389246494100978 | \([0.9817749986186650,\,0.9817749986186652]\) |

At each pair of bracket endpoints the actual zero counts, with multiplicity, are \(n-1,n\). Since off-line zeros occur in same-height reflected pairs, each unit count jump also isolates a simple critical-line zero in its bracket. The five raw coordinates, in order \(0,6,9,11,14\), have maximum absolute difference between \(0.0000191220292410\) and \(0.0000191220292540\). Their closed error boxes therefore intersect. [Directed replay output](certificate.json)

For two scalar probabilities at distance \(\Delta\), their closed error intervals intersect exactly when \(\varepsilon_6\ge\Delta/2\). The certificate encloses \(\Delta/2\) in \([0.0896581880259956,0.0896581880259957]\). At equality the shared observation is the midpoint, which can be combined with any shared raw reading. For \(\varepsilon_6\le0.08965818802599\), the fixed threshold \(0.89211681059267\) lies strictly between the error intervals. More generally, unequal absolute error radii suffice when they sum to less than \(\Delta\). For any observation consistent with the reference in the first five coordinates, only that reference and its sole alias can still be candidates in the published height domain. The disjoint sixth intervals then make every six-coordinate observation consistent with the reference unique. The result identifies the named reference in that domain. \(P_s\) alone is even and periodic.

## Preparation, propagation and detection

Use the same unknown \(\gamma\) in the two channels and use a stable calibrated conversion from that clock to the neutral evolution. Prepare the normalized site state on the grounded neutral sector and measure the site projector with the two outcomes return and no return. Coherence through the evolution is required between the two site components. A band measurement or a measurement of their relative phase is unnecessary.

On these site states one may implement the evolution with the graph-local generator \(B-I\), whose off-diagonal entries are supported on the shell edges. For \(\vartheta=\gamma\log(19)/18\), \(e^{i\vartheta(B-I)}|s\rangle=B^{i\gamma}|s\rangle\) because the generator is \(0\) and \(18\) on the two supported eigenspaces. With a Hamiltonian \(H=\kappa(B-I)\), \(\kappa>0\), and duration \(t=\hbar\vartheta/\kappa\), the Schrödinger sign conjugates the return amplitude and preserves the probability. The time conversion requires the shared clock as an input independent of any inferred ordinal.

The five raw readouts use \((M(\gamma)^3)_{ii}\) for the original charged \(19\times19\) Hermitian hopping matrix with Berry phases, two arc clocks, and unit edge amplitudes. The sixth uses the grounded \(18\times18\) neutral Laplacian with its degree diagonal and uncharged hops. The neutral preparation and projection can use the same coordinates as charged detector 6 while remaining distinct operations.

The error budget applies to the resulting probability estimate. A phase error bounded by \(\delta_\phi\) contributes at most \((17/162)\delta_\phi\) to absolute probability error, since \(|\cos x-\cos y|\le|x-y|\). Include preparation, detection, leakage and decoherence in the remaining systematic error budget. For example, if their total contribution together with phase error is at most \(\eta\), and each shot is a fresh independent Bernoulli trial with a stable implemented probability, the empirical fraction is within an additional \(r\) with failure probability at most \(2e^{-2Nr^2}\) after \(N\) shots. Take \(\eta+r\le0.08965818802599\) to apply the certified decision rule at that confidence. The bound on mean readouts alone gives a deterministic separation of the error boxes.

## Replay and scope

Use Python 3.12.13 and python-flint 0.9.0 (FLINT 3.6.0). From this directory in the research checkout, run

~~~sh
python3 -B replay.py --inputs ../../replay | diff - certificate.json
~~~

For single-file replay, download `replay.py` and `certificate.json` alongside the two small pinned inputs and omit `--inputs`. The program verifies each SHA-256, enumerates the graph and all site weights, computes the four zero counts and both raw matrices, and encloses the neutral probabilities and separation. Certificate interval endpoints are integers in units of \(10^{-16}\). [Graph input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py) · [Census JSON input](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json) · [Replay](replay.py) · [Certificate](certificate.json)

This establishes a finite neutral-sector discrimination test under the stated grounding, clock and measurement inputs. A common microscopic action still has to derive those inputs and connect them to the gauge and Higgs thresholds, charged chiral families, Yukawa and baryon selection rules, and continuum gravity and vacuum scale. All four unification problems remain open. [Four-question research map](../../README.md#统一问题研究图谱)
