# Two separate zero windows under a real signed-curvature source

The marked prime-19 cubic probe and the classical positive-flux energies give the same complete ranking on the two prescribed height windows at zero source whenever the common probe coupling exceeds \(409.312027092\ldots\). The sum over the holdout window \((2048,4096]\) sets this threshold. With an additional real source \(h\) coupled linearly to signed second-factor curvature, a single coupling retains the ordering under both orientations exactly when \(|h|<9\) and \(\eta\Delta_{\min}>2(9+|h|)\). Here \(\Delta_{\min}\) is the smaller of the two certified probe gaps. At \(|h|=9\), flux three can remain the unique minimum with flux one second. A negative large-flux slope in one orientation excludes any all-real-source result. [Published cubic probe and marked origin][probe] · [Classical flux energy and real linear deformation][action]

## Fixed signed pairs

Use the published product of two square elliptic curves, periodic spin and lowest-band compression of the same coordinate multiplier in each positive sector. The cubic trace is \(e^{-3\pi/(2N)}e^{-3i\gamma\log(19)/N}\) if \(N\mid3\), and zero otherwise, by the finite sum over magnetic residues. With marked origin zero and \(W=[0,2048]\) or \((2048,4096]\), put
\[
Z_{W,N}=\frac{2e^{-3\pi/(2N)}}{2048}\sum_{\gamma\in W,\ \gamma>0} e^{-3i\gamma\log(19)/N}\quad(N=1,3).
\]
Set \(Z_{W,N}=0\) for every other positive integer \(N\). Each window uses the same inverse width as the published prefix. The second sum uses only the zeros above 2048. The orientations use \(Z_{W,N}\) and \(\overline{Z_{W,N}}\). With half the oriented normalization on each member of a conjugate pair, their sum is exactly \(R_{W,N}=\Re Z_{W,N}\), in either orientation. The imaginary components \(I_{W,N}=\Im Z_{W,N}\) change sign on reversal. The conjugation follows from the fixed opposite flat-angle conventions. [Probe formula][probe] · [Orientation and paired sum in the vortex harmonic][orientation]

Arb orders and encloses all the actual zeros in each window and certifies the following strict intervals. The coupling in the last column is \(18/(R_{W,1}-R_{W,3})\), the crossing at zero source.

| Height window | Zero ordinals | \(R_{W,1}\) | \(R_{W,3}\) | Zero-source coupling threshold |
| --- | --- | --- | --- | --- |
| \([0,2048]\) | 1–1561 | \((-0.000210401779,-0.000210401778)\) | \((-0.044603706224,-0.044603706223)\) | \((405.466550077,405.466550078)\) |
| \((2048,4096]\) | 1562–3573 | \((-0.000375266922,-0.000375266921)\) | \((-0.044351497301,-0.044351497300)\) | \((409.312027092,409.312027093)\) |

## Ordering of all positive sectors

Use the source's unit-volume, shape-relaxed, noncondensed range \(0<\kappa\le6\), in its normalized energy units. For each orientation \(\sigma\in\{+1,-1\}\) use positive magnitudes \(N\in\mathbb Z_{\ge1}\) and write the signed second-factor curvature in flux units as \(\sigma N\). The paired probe term is orientation even. Keeping the same lab value of the real source \(h\) across the two orientations gives the finite-data score
\[
E_{W,\sigma}(N)=(9-\sigma h)N+\kappa^2/2+\eta R_{W,N}.
\]
The source has the sign convention \(-h\sigma N\) and units of normalized energy per unit flux. This defines an additive real energy, as in the published real linear deformation. Reflecting the source together with the orientation preserves the score. The sign of the curvature used here is a second-factor flux convention.

Let \(a=9-\sigma h\) and \(\Delta_W=R_{W,1}-R_{W,3}>0\). If \(a<0\), the inactive sectors \(N\ge4\) give a sequence tending to \(-\infty\). For \(a\ge0\), flux three can beat flux one only if \(\eta\Delta_W>2a\), since \(E(1)-E(3)=\eta\Delta_W-2a\). That forces \(\eta>0\). Then \(E(2)-E(1)=a-\eta R_{W,1}>0\) and each \(N\ge4\) has energy at least \(E(2)\). These conditions hence give a unique minimum at three and a unique runner-up at one. The complete ordering is \(3,1,2,4,5,\ldots\) when \(a>0\). At \(a=0\), the inactive sectors all tie above flux one. With the common coupling at equality in the crossing inequality, three and one tie for first.

Over both windows and both orientations the worst slope in the crossing inequality is \(9+|h|\), and the worst gap is \(\Delta_{\min}=\Delta_{(2048,4096]}\). For a prescribed closed source range \(|h|\le H\), the entire strict ranking holds exactly for \(0\le H<9\) and \(\eta>2(9+H)/\Delta_{\min}\). Taking \(H=9\) retains only the two strict leading ranks and requires \(\eta>36/\Delta_{\min}\), whose threshold is in \((818.624054184,818.624054185)\). At \(\eta=410\), the strict ranking holds for \(|h|<410\Delta_{\min}/2-9\), with this radius in \((0.015127227,0.015127228)\). The integer \(\eta=406\) attains the ranking at zero source in the first window and fails in the second. These integers illustrate certified inequalities, and both the prime and the two height cuts are fixed inputs.

The discrete second difference about flux three is
\[
E_{W,\sigma}(2)-2E_{W,\sigma}(3)+E_{W,\sigma}(4)=-2\eta R_{W,3}.
\]
For \(\eta>0\) it is positive in both windows and independent of the linear source. The crossing against flux one and the sign of the large-flux slope still govern the global ranking.

If the real source instead varies the orientation-odd quadrature of the fixed data, write the probe term as \(\Re[(\eta+it)(R_{W,N}+i\sigma I_{W,N})]\) with \(t\in\mathbb R\). At \(a\ge0\), the two leading ranks then require both
\[
\eta\Delta_W-\sigma t(I_{W,1}-I_{W,3})>2a,\qquad
\eta R_{W,1}-\sigma t I_{W,1}<a.
\]
The first inequality fails for some real \(t\) at every fixed finite \(\eta\). The certified \(I_{W,1}-I_{W,3}\) is strictly negative in the first window and strictly positive in the second. This is a separate variation of the source with the same marked data.

## Evidence and scope

The proof is the analytic comparison above with finite Arb enclosures. The replay checks the prefix against the published marked certificate, certifies the four boundary ordinates and both zero counts with FLINT, evaluates the forward and reverse harmonics, and verifies the rational intervals. It uses all 1561 and 2012 zeros in the two windows, with no cutoff search. Run `python3 -B ch39-prime19-signed-curvature-two-windows.py` in the replay directory with python-flint 0.9.0 and FLINT 3.6.0 and compare stdout with the committed JSON. [Replay](ch39-prime19-signed-curvature-two-windows.py) · [Certificate](ch39-prime19-signed-curvature-two-windows.json)

This addresses the second unification question, specifically selection of the three-family candidate among the positive flux magnitudes in the specified model. The original action would need to produce the cubic term and fix its coupling, orientation and real source, together with the marked origin and prime-to-holonomy rule. A dynamical derivation would also need the backreaction of the probe and comparison with the zero and negative flux sectors in the same physical action. The shell supplies the motivation for the probe degree in the predecessor. Its dynamical map to the continuum probe remains open. Gauge unification, the Higgs scale and gravity require their own derivations from that same action.

[probe]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ae6603ce787cdae5de1ce94f308bb7e39c05231/experiments/ch39-omega-research/replay/ch39-prime-cubic-flux-selector.md
[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/ffa4a2aab81d71d17d355e5d2d655f93fe3d2a86/experiments/ch39-omega-research/replay/ch39-vortex-flux-selection.md
[orientation]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdb8a8885802c8bed006956c2852e89b879b04ae/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md
