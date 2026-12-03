# Finite three-component gauge distance at unit mean bare Newton coefficient

For the 49,395 positive Riemann-zeta ordinates strictly below height 40,000, the minimum of `||E H||∞` at exact `E b = 1` is attained in **[2.633795691737, 2.633795691738]**. Every minimizing law assigns positive probability to exactly the three ordinates in the table, with the same marginal probabilities. The calculation is a conditional written proof with directed Arb enclosures. [Certificate](certificate.json) · [Zero verification and fixed shell model][ordinates]

| Zero ordinal | Height (approx.) | Probability (approx.) | Log mass unit in one witness (approx.) |
| ---: | ---: | ---: | ---: |
| 4847 | 5305.526333012086 | 0.937800539810 | 31.683067297981 |
| 18139 | 16570.353852009779 | 0.053020598766 | 28 |
| 43771 | 35941.094386870464 | 0.009178861423 | 24 |

## Model and admissible laws

Use the pole-grounded nineteen-point Behrend shell and its independent 49-point monic cubic. At an actual zero height γ, keep the two charged clocks, central input couplings, one-loop reference matching scale v, one-loop heavy Dirac matching and coupled light running of the pinned model. The signed residual H is the high side plus heavy thresholds minus the upward-run low side, in units of `2π α⁻¹` and in GUT U(1), SU(2), SU(3) order. The normalized bare coefficient is
```text
b = (4π/(3√5)) (v/(M_P g_low))² (γ² + 1823/60),
M_P = 1.22089 × 10¹⁹ GeV.
```
The law can choose any probabilities on the verified finite roster and any admissible common mass unit per draw. Each of the nine masses is the common unit times its positive dimensionless eigenvalue. All nine individually obey the open window `1000 GeV < m < √(4π) v`. The probability and unit witness is determined by the constrained optimization. Microscopic selection of these readouts remains open. [Absolute matching][matching] · [Central Regge and gauge normalizations][pair]

Let `s = log(unit / GeV)`, let `I` be the source's gauge-by-sector Dirac index matrix, and let `ℓ` contain the three logarithms of the geometric means of the positive dimensionless eigenvalues, in X, E, C order. The determinant identity gives three positive eigenvalues in each sector when the Krylov product `F` is nonzero, with `ℓ = log|F|/3` sector by sector. Since all row sums of `I` equal 3/2, `H = h − 6s(1,1,1)`, where `h` is the signed residual at `s = 0`. Equivalently the residual is `4I(k−k⁽⁰⁾)−δ`, with `kⱼ = log(v/mⱼ)` for sector geometric means and `δ` the displacement of the coupled light flow from one loop. The open interval for `s` has endpoints `log(1000/min λ)` and `log(√(4π)(v/GeV)/max λ)`, using extrema over all nine eigenvalues. [Matching and determinant identities][matching]

## Global finite certificate

At each height write `A = h_SU2 − h_U1` and `B = (h_SU3 − h_SU2)/2`. Define the probabilities p at the three tabulated zeros by the exact equations
```text
Σ p = 1,    Σ p b = 1,    Σ p A = 0.
```
Take `s₂ = 28`, `s₃ = 24` and solve `6 Σ p s = Σ p (h_SU2 + h_SU3)/2` for `s₁`. The directed solves certify invertibility and strictly positive p. The replay verifies every individual strict mass inequality for this choice. The equalities give `E H = (−d,−d,d)` with `d = Σ p B`.

Independently define a, c, k by the three exact equations `B + a A = c + k b` at the same zeros. The directed solve certifies invertibility and `0 < a < 1/2`. Thus `y = (−a,a−1/2,1/2)` has unit L1 norm and zero component sum, so `y·H = B+aA` at any allowed unit. The proof checks positive slack `y·H − c − k b` at every other zero, with uniform certified lower bound 0.127604287349. The three support equalities hold by construction. For every admissible law,
```text
||E H||∞ ≥ y·E H ≥ c + k E b .
```
At unit mean bare response, `c+k=d` by the defining equations. Strict slack and equality in the norm inequality force every optimum onto these three zeros with `E H = (−d,−d,d)`. Invertibility fixes the three probabilities. The displayed units give one feasible schedule.

For all 49,395 rows the replay verifies nonzero determinant products and positive width of the strict mass window. If `M` bounds the largest eigenvalue of a sector, its smallest is at least `|F|/M²`. A uniform matrix norm bound or the individual matrix row sums supply M. The certificate's width lower bound is a sufficient enclosure. At the three support heights, independent direct determinants and shifted Hermitian Schur inertia bound all nine eigenvalues, and the source's absolute matching formula with its own light-flow evaluation checks the mean residual. The exact primal and dual definitions prove equality. The independent numerical discrepancies are enclosed within ±10⁻¹². [Directed replay](replay.py) · [Certificate](certificate.json)

## Local heat and scope in Chapter 39

The condition `E b = 1` fixes the **bare** coefficient. For the separate parity-even local proper-time prescription with a common cutoff per draw, fixed signed heat census, zero bare volume and tree vacuum energy, and nonnegative local vacuum curvature, the source proves `|E K_ind| < 4.4×10⁻⁷`. Its vacuum and trace estimates depend on a uniform bosonic bound and allow correlations between cutoff and height and arbitrary nonnegative fermion masses in the fixed census. Measured total normalization `E b + E K_ind = 1` then implies `|E b−1| < 4.4×10⁻⁷`. The same finite dual inequality, with `k > 0`, gives `||E H||∞ > 2.633795682693` under these local heat conditions. The sharp attained interval above applies at exact unit **bare** mean. The strict mass-window check holds at the witness regardless of which cutoff law is used. [Local heat bound][heat] · [Certificate](certificate.json)

- **Q1, gauge and Higgs.** This excludes exact mean gauge matching at unit mean bare response on the finite roster in the fixed mass model. A common action still needs to select the law and mass scales, derive the Higgs sector and electroweak scale, and give the heavy and mixed threshold corrections. [Absolute matching][matching]
- **Q2, chirality and families.** The interacting Weyl operator and measure, mirror exclusion, and selection of exactly three light families remain open. [Original research map][map]
- **Q3, flavor and proton stability.** The light Yukawa, mixing and neutrino observables and the proton-decay coefficient or exact selection rule remain open. [Original research map][map]
- **Q4, gravity and vacuum.** The gravity input is the central bare coefficient with the separate conditional local heat bound. A common action still needs the curved background equations and Lorentzian helicity-two limit. [Local heat bound][heat]

The sharp optimum is for the finite roster and the common mass multiplier within each draw. The all-height projection bound and the separate normalization and charge-law experiments address different optimization domains. Complete first-principles answers to the four questions remain at 0/4. [All-height projection][ordinates] · [Sector normalization][sectors] · [Charge laws][laws]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. From this directory run

~~~sh
set -o pipefail
OPENBLAS_NUM_THREADS=1 python3 -B replay.py | diff -u certificate.json -
~~~

The script reads the verifier and its inputs by immutable Git commit, verifies their SHA-256 digests before use, then regenerates all 49,395 ordinate boxes and checks full-strip counts between blocks and at the cutoff. It checks the digest of the regenerated dyadic-box stream. The replay accepts locally supplied immutable scripts via `--source DIRECTORY` and their pinned dependency hierarchy via `--pins DIRECTORY`. The two larger eigenvalues in each support sector use fixed rational trial brackets certified by directed inertia checks. The proof uses no floating-point optimizer or archived ordinate data. [Immutable verifier and dependency paths][ordinates] · [Replay](replay.py)

[ordinates]: https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates
[matching]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[pair]: https://github.com/the-omega-institute/trureturing-experiments/tree/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md#any-common-cutoff-with-nonnegative-vacuum
[sectors]: https://github.com/the-omega-institute/trureturing-experiments/tree/c143d3345c1f615eff018b6398915f6733e8ca3d/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity
[laws]: https://github.com/the-omega-institute/trureturing-experiments/blob/b6a4476bd38c13e31c85078527a3c474ee2ff9cd/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity/README.md
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/README.md#统一问题研究图谱
