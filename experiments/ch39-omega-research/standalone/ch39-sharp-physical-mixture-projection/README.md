# Sharp physical-mixture projection at unit bare Regge mean

In the central-input, fixed-cubic model on the nineteen-point Behrend shell, the maximum of \(\mathbb E f\) at \(\mathbb E b=1\) lies in \([3.2271020553,3.2271020555]\). The unique maximizing marginal on actual positive Riemann zeta ordinates is supported at ordinals 4,847 and 18,139, counting from 1. Each support admits a common mass unit for all nine heavy Dirac masses. The result is a conditional written proof with directed interval arithmetic. [Certificate](certificate.json) · [Fixed cubic and physical matching][anchor]

## Fixed model and exact value

Let \(X,E,C\) denote the charge sectors \((-4,6,1)\). For each draw, let \(\ell_j\) be the logarithm of the geometric mean of the three positive eigenvalues in sector \(j\) of the fixed 49-point monic cubic comparison. Each mass is \(m=s\lambda\) for a common \(s>0\) on that draw, and every mass must satisfy \(1000\,\mathrm{GeV}<m<\sqrt{4\pi}\,v\). The quantities to average are

$$
 f=\ell_X-\frac{109\ell_E+159\ell_C}{268},\qquad
 b=\frac{4\pi}{3\sqrt{5}}\left(\frac{v}{M_Pg_{\mathrm{low}}}\right)^2
       \left(\gamma^2+\frac{1823}{60}\right).
$$

The coefficients in \(f\) sum to zero, so the draw-dependent \(s\) cancels. The reference \(v,g_{\mathrm{low}}\) is evaluated at the same ordinate \(\gamma\), with \(g_{10}/g_5=1\), central input couplings \((0.467453,0.63811,1.0583)\) at \(1\,\mathrm{TeV}\), and \(M_P=1.22089\times10^{19}\,\mathrm{GeV}\). [Reference and determinant identity][prefix] · [Bare Regge coefficient][regge]

| Ordinal | \(b\) (approx.) | \(f\) (approx.) | Probability (approx.) | Witness \(s\) in GeV |
| ---: | ---: | ---: | ---: | ---: |
| 4,847 | 0.532987603748 | 3.1252921720 | 0.899912777977 | 2,166,770,936,416 |
| 18,139 | 5.199041739437 | 4.1425037734 | 0.100087222023 | 1,445,359,701,069 |

Write \(l=4847\) and \(r=18139\) for the two ordinals. Their exact probabilities are \(w_r=(1-b_l)/(b_r-b_l)\) and \(w_l=1-w_r\). This gives \(\mathbb E b=1\) identically. Put \(d=(f_r-f_l)/(b_r-b_l)\) and \(I=f_l+d(1-b_l)\). The exact maximum is \(I=w_lf_l+w_rf_r\). Characteristic determinant signs across disjoint positive eigenvalue brackets certify all three positive eigenvalues per sector, using the opposite-sign pairing of the fixed comparison. The nine masses at each witness scale satisfy both strict mass inequalities. The smallest lower or upper log margin across these eighteen masses exceeds \(3.80479\). [Eigenvalue pairing and determinant][prefix] · [Mass enclosures and margins](certificate.json)

## Supporting line through height 80,000 and beyond

At each finite ordinate the determinant of the six-column Krylov matrix yields \(\ell_j=\frac13\log|\det K_j|\). The checker uses the pinned polynomial evaluation of the determinant on the two clock phases and compares it with the full determinant at the two support ordinates. It certifies \(I+d(b-1)-f>0\) at every other ordinate through height 80,000, even before imposing the mass-window test there. The smallest certified slack lower endpoint through height 40,000 is above \(0.1860037\). For the extension from 40,000 to 80,000 every slack exceeds \(7.2322086\). [Determinant reduction and its hypotheses][prefix] · [Replay](replay.py) · [Certificate](certificate.json)

The replay independently encloses 49,395 ordinates through height 40,000 and 58,219 more through 80,000. FLINT encloses a critical-line zero in each strictly ordered, disjoint dyadic box, then checks the full critical-strip zero count between blocks and at both cutoffs. The full count at 80,000 and at \(80{,}000+2^{-10}\) is 107,614, counted with multiplicities. These counts and the disjoint boxes give complete coverage through height 80,000. [Pinned zero verifier][zeros] · [FLINT zero routines][flint]

On every admissible draw the logarithms of the three geometric mean masses lie in an interval of width \(\log(\sqrt{4\pi}\,v/(1000\,\mathrm{GeV}))\). Since \(109/268+159/268=1\), this bounds \(|f|\) by that width. The interval for the reference scale gives the uniform upper bound \(28.623\). The chord response \(\epsilon=E_3(1-2/(4\gamma^2+1))\) is positive and increasing for \(\gamma\ge 14\). In the reference matching formula, \(z=\mathrm{const}-(804/42)\log\epsilon\), \(\log g_{\mathrm{low}}=z-\log(2)/2\), and \(\log v=\mathrm{const}-(63/67)z\). Thus \(v/g_{\mathrm{low}}\) is proportional to \(\epsilon^{260/7}\), and \(b\) increases. The supporting line has \(d>0\) and already exceeds \(29.42717630\) at height 80,000. It strictly dominates \(f\) on the entire physical tail. [Reference and monotonicity][signed] · [Certificate](certificate.json)

Averaging gives \(\mathbb E f\le I+d(\mathbb E b-1)\) for any admissible distribution with finite \(\mathbb E b\). At \(\mathbb E b=1\), equality requires all probability to be on the two support ordinates, and the mean fixes their probabilities. The certified mass witnesses attain equality.

## Implication for the original four questions

For the pinned one-loop heavy thresholds and coupled light running, \(Q=L/804-W/16\) satisfies \(Q\cdot H=r_{\mathrm{gauge}}+3\sigma/4-f\), with \(L=(115,-333,218)\), \(W=(5,3,-8)\) and \(\sigma=W\cdot\delta/12\). Here \(H\) is the high-side plus heavy-threshold inverse coupling vector minus the evolved low-side vector, and \(\delta\) is the difference between the coupled and one-loop light trajectories at \(v\). The certificate gives \(Q\cdot\mathbb E H>4.01104\) at exact unit bare mean in \(2\pi\alpha^{-1}\) units. It also gives \(Q\cdot\mathbb E H>4.01103\) under \(\mathbb E b<1+4.4\times10^{-7}\), the necessary bare-mean condition for the measured Newton normalization and nonnegative local vacuum coefficient in the specified heat prescription. [Two matching projections][signed] · [Newton and vacuum condition][heat]

This constrains Q1 gauge matching jointly with the Q4 bare Einstein budget. The optimizing probabilities and witness mass units are variational choices. A common microscopic action still needs to predict the Higgs sector and heavy scales for Q1, derive interacting chiral families for Q2, derive the light flavor and proton observables for Q3, and derive the physical gravitational dynamics for Q4. The count of complete common-action solutions is \(0/4\). [Original research questions][map]

## Reproduce

From this directory, use Python 3.12 with python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The checker fetches source files from immutable GitHub commits, verifies SHA-256 before loading them, and regenerates all ordinate boxes and strip counts with one FLINT thread. The certified run used FLINT 3.6.0 and took about 20 minutes. For an offline replay, pass `--pins DIRECTORY` to read the same source files under `DIRECTORY/<commit>/<path relative to experiments/ch39-omega-research>`. The source paths and digests are in the pinned scripts and in [replay.py](replay.py).

~~~sh
python3 -m pip install python-flint==0.9.0 numpy==2.5.4 sympy==1.14.0
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[prefix]: https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates/zeros.py
[anchor]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[regge]: https://github.com/the-omega-institute/trureturing-experiments/tree/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros
[signed]: https://github.com/the-omega-institute/trureturing-experiments/tree/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget
[heat]: https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/README.md#统一问题研究图谱
[flint]: https://flintlib.org/doc/acb_dirichlet/zeta-zeros.html
