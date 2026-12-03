# Joint local gauge matching and its bridge-mass exclusion

On the oriented nineteen-point cubic shell, the two independent split-bridge gauge differences have a common root near \((0.382914891822704,-0.341454485798628)\) radians. The Jacobian is nonsingular. For each \(u\in[0,1]\) and fixed \(v\in[7.59,7.63]\times10^{14}\) GeV with the stated high-side prescription, a nearby root persists. The smallest color–weak bridge mass is below 1 TeV and all three largest masses exceed the perturbative locking ceiling throughout that family. The evidence is a written finite-model argument and directed 256-bit Arb checks. [Certificate](certificate.json) · [Original projection test][range] · [Research map][map]

## Matching conventions

Use the \(R=\omega\) character and the signed cubic \(D_q=A_q(a,b)^3-A_q(-a,-b)^3\) of the pinned oriented shell. The angles are \(a=(\theta_{724}-\theta_{244})\gamma,\ b=(\theta_{804}-\theta_{244})\gamma\bmod 2\pi\). The two clock coordinates in the prime-phase convention are \((a,a-b)/(2\pi)\). In sector order \(X,E,C\) the physical charges are \((-4,6,1)\). When \(F_q=(\sqrt3-i)\det K_q/2\ne0\), the positive eigenvalues \(\lambda_{j,q}\) have product \(|F_q|\) and their negatives complete the spectrum. The masses in this test are \(s_m\lambda_{j,q}\) for one positive unit \(s_m\). [Signed cubic, spectrum and clock convention][range]

Let \(A_i=\alpha_i^{-1}\), \(Y_i^{(0)}=2\pi A_i(1\,\mathrm{TeV})\), and \(t=\log(v/(1\,\mathrm{TeV}))\). Define \(\delta_i=2\pi(A_i^{\rm coupled}(v)-A_i^{\rm one\,loop}(v))\) for upward flows with identical initial values. The residual in \(2\pi A_i\) units is high side plus thresholds minus the upward-run low side,
\[
 H_i=8\pi^2/g_{\rm low}^2+S_i+V_i+F_i^{\rm th}-Y_i^{(0)}+b_it-\delta_i .
\]
Here \(b=(41/10,-19/6,-7)\) and \(S_i\) comes from the exact locking Hessian. For equal high-side couplings \(g_5=g_{10}=2g_{\rm low}\), let \(z=\log(\sqrt2g_{\rm low})\) and \(h=(0,2,3)\). The pinned hierarchy formula gives \(V_2=(7/2)[5\log(4g_{\rm low})+3z+25\log(2g_{\rm low})]-33/6\). The split formula gives \(V_i-V_2=(h_i-2)(-7z/2+1/6)\). [Split equation][split] · [Absolute weak threshold][fit] · [Scalar Hessian][scalars] · [Coupled light ODE][light]

For each sector use the geometric mean \(m_j\) of its three Dirac masses. The fermion term is \(4\sum_j I_{ij}\log(v/m_j)\), where \(I_X=(4/5,0,1/2), I_E=(3/5,0,0), I_C=(1/10,3/2,1)\). The indices sum to \(3/2\) in each gauge component. The projection \(L=(115,-333,218)\) contracts the indices to \((201,69,-270)\) and annihilates \(b\). The projection \(w=(5,3,-8)\) contracts the indices to \((0,3,-3)\) and \(w\cdot b=67\). Thus the signed fermion projections are \(-804\log R_{\rm eff}\) and \(+12\log(m_C/m_E)\), where \(R_{\rm eff}=m_Xm_E^{23/67}/m_C^{90/67}\). [Physical indices and split projections][split]

For \(\epsilon=E_3(u)\), the original unsplit reference sets \(42z=L\cdot(Y^{(0)}-S)+2-804\log\epsilon\) and \(67t_\star=w\cdot(Y^{(0)}-S-V)\). Keeping those high-side inputs yields
\[
 \begin{aligned}
 L\cdot H&=804(r-\log R_{\rm eff}),&
 r&=-\log\epsilon-L\cdot\delta/804,\\
 w\cdot H&=12(\log(m_C/m_E)-\sigma),&
 \sigma&=(w\cdot\delta-67(t-t_\star))/12 .
 \end{aligned}
\]
At \(u=1,\ t=t_\star\), the replay encloses \(v\) in \([760578745021003,760578745021004]\) GeV, \(e^r\) in \([7687.2540473,7687.2540474]\), and \(12\sigma\) in \([-27.34681855,-27.34681854]\). The wider scale family gives \(w\cdot H>27\) whenever \(m_C=m_E\). [Cubic response][chords] · [Hierarchy benchmark][benchmark] · [Certificate](certificate.json)

## Root and actual-ordinate density

Set \(k_C=\exp(3(-r-23\sigma/67))\) and \(k_E=k_C\exp(-3\sigma)\). On the branch \(F_X,F_E,F_C<0\), the equations are equivalent to \(P_E=F_E-k_EF_X=0\) and \(P_C=F_C-k_CF_X=0\). This form avoids dividing by the small \(C\) determinant during the contraction proof. The replay differentiates the pinned determinant by column multilinearity and exchanges the two clock labels to obtain the partial derivative in \(b\). For the center \(x_0\), radius \(\rho\), and point preconditioner \(M\), it verifies
\[
 |(MP(x_0))_i|+\rho\sum_j |(I-MDP)_{ij}|<\rho
\]
throughout the square. The row sums below one imply a unique fixed point of \(x\mapsto x-MP(x)\) there. The determinants of \(M\) and \(DP\) have strict signs. At the root, differentiating the log equations gives \(\det D(L\cdot H,w\cdot H)=1072\det DP/(F_EF_C)\), in \((a,b)\) order. At the fixed benchmark this determinant is in \([6.03,6.04]\times10^{20}\). Uniqueness for the scale family is within this sign branch. Its square has half-width \(3\times10^{-10}\) radians and both contraction row sums are below \(0.0007\). The coupled light Taylor enclosure uses 2048 steps followed by an interval tube for variable time. [Certificate](certificate.json) · [Determinant and derivatives][range] · [Flow enclosure][light]

On the square of half-width \(10^{-21}\) radians at the benchmark, both projected residuals have magnitude below \(10^{-6}\) in \(2\pi A\) units. The same square works with \(u(\gamma)=1-1/[2(\gamma^2+1/4)]\) and \(t=t_\star(u(\gamma))\) for every actual ordinate \(\gamma\ge100000\) in the square. The residual bounds there are \(1.185\times10^{-9}\) and \(5.0\times10^{-11}\). The pinned integer-independence and ordinate equidistribution give the square natural density \(10^{-42}/\pi^2>10^{-43}\) among positive ordinates counted with multiplicity. The joint tolerance event has at least this lower natural density. The calculation leaves individual hitting ordinals and exact hits undetermined. Exact matches at fixed inputs have density zero, since \(F_E^2-k_E^2F_X^2\) is real analytic and its derivative at this root is nonzero by the Jacobian test. For the varying benchmark the exact matches eventually lie in arbitrarily small neighborhoods of this same limiting analytic zero set, since \(k_E(\gamma)\to k_E(1)\) and \(F_X\) is bounded on the torus. Their upper density is also zero. [Equidistribution and multiplicity][range] · [Certificate](certificate.json)

## Absolute bridge masses

Both differences eliminate \(6\log(v/s_m)\). Writing \(O_i=H_i-F_i^{\rm th}\) and \(\ell_j=\log|F_j|/3\), use the remaining weak component to set \(\log(s_m/v)=(O_2-4\sum_j I_{2j}\ell_j)/6\). Both projections vanish, so the three residuals are equal and this sets each to zero in the stipulated logarithmic equations. The benchmark gives \(s_m\in[172111219795372,172111219795374]\) GeV. Shifted Schur pivots enclose the two larger positive eigenvalues in each sector. A Hermitian row-sum bound and Weyl's inequality extend those brackets across the squares. The product identity encloses each smallest eigenvalue. [Certificate](certificate.json)

| Sector | Smallest mass (GeV) | Middle mass (GeV) | Largest mass (GeV) |
| --- | ---: | ---: | ---: |
| \(X\) | \([8.77,8.95]\times10^{10}\) | \([1.57,1.61]\times10^{14}\) | \([6.31,6.44]\times10^{17}\) |
| \(E\) | \([2572,2974]\) | \([1.84,1.88]\times10^{14}\) | \([3.75,3.83]\times10^{17}\) |
| \(C\) | \([372,393]\) | \([3.12,3.19]\times10^{12}\) | \([1.70,1.74]\times10^{17}\) |

The table covers the entire scale family. At the fixed benchmark, the smallest \(C\) mass is 381–382 GeV and the largest \(X\) mass exceeds \(\sqrt{4\pi}\,v\) by a factor greater than 236. All six smaller masses lie below \(v\), and each largest mass lies above \(\sqrt{4\pi}\,v\). These exclusions also hold on the tolerance square with the weak-component mass unit, including the actual-height test. The largest-to-smallest spectral ratio exceeds \(1.64\times10^{15}\) across the scale family, while \(1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v\) permits a spread less than \(2.71\times10^{12}\). No common unit repairs the mass window at those roots. [Certificate](certificate.json) · [Perturbative matching assumptions][range]

## Scope for the four questions

- **Q1.** The root belongs to the prescribed clock atlas with an assumed orientation and high-side prescription. The physical mass window excludes this raw cubic spectrum locally. The 49-point selector preserves the determinant products for its filtered cubic, whose individual masses require separate bounds. The pinned same-site locking vertices share the \(C,E\) mass terms and fail the second projection with these matching inputs. A microscopic derivation still requires selection of the background, scales and operator, consistent heavy and mixed decoupling, and Higgs and electroweak matching. [Finite selector][selector] · [Microscopic locking fields][fields]
- **Q2.** Three positive directions per bridge charge come with three negative directions. An interacting chiral measure, mirror exclusion and selection of exactly three light families remain open. [Baryon-compatible character][baryon]
- **Q3.** The pinned baryon rule has assumptions on the light projections and measure. The two fixed on-site Yukawa vertices have rank one. A derivation of flavor and the proton amplitude from the same action remains open. [Local Yukawa and baryon constraints][baryon]
- **Q4.** The proper-time vacuum bound uses separate regulator and volume inputs. The Lorentzian helicity-two limit, Newton normalization and the positive vacuum scale still need a microscopic derivation. [Vacuum bound][vacuum] · [Original questions][questions]

## Replay

Use Python 3.12 with python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The script fetches six immutable inputs and checks their SHA-256 digests. The offline option --pins DIRECTORY expects the same files under their commit IDs and paths relative to the research directory. The integer endpoints in the certificate use the units given in their keys. Run from this experiment directory.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[range]: https://github.com/the-omega-institute/trureturing-experiments/blob/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range/README.md
[split]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[fit]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[scalars]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-locking-scalar-spectrum.py
[light]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[chords]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[benchmark]: https://github.com/the-omega-institute/trureturing-experiments/blob/147d16cf5cd8504b153b691644b08d0f0e5a0ef7/experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge/README.md
[fields]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[vacuum]: https://github.com/the-omega-institute/trureturing-experiments/blob/6be7e2c2b92400e8076ec07e8982b434d77cad57/experiments/ch39-omega-research/standalone/ch39-averaged-charged-resolution/README.md
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/f9087066838fd56fcd20b39b6480deb740e7d658/experiments/ch39-omega-research/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
