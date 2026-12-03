# Two-loop Dirac decoupling at the physical nineteen-site gauge root

The numerical continuation of the certified positive-phase root from `dddd962e` loses the nine-mass window in both matching prescriptions. When only the running below the locking scale receives the new two-loop terms, the heaviest $E$ mass reaches the ceiling at homotopy weight $0.08142968$. With a fixed two-sided diagonal reference it reaches the ceiling at $0.05572036$. At full weight the heaviest $E$ and $X$ masses exceed the ceiling in both prescriptions. The three gauge matching residuals still close numerically. [Original interval-certified root][absolute] · [Replay](replay.py) · [Numerical data](results.json)

## Inputs and conventions

Use the grounded nineteen-site Behrend shell and the physical $R=\omega$ compression, with charges $q=(-4,6,1)$ for $X=(\bar3,1)_{-2/3}, E=(1,1)_1, C=(3,2)_{1/6}$. Reconstruct the signed orientation and the independently selected 49-point polynomial
$p(x)=x^3-40.2404526977040\ldots x^2+515.231725327827\ldots x$.
The masses in each sector are the three positive eigenvalues of $p(A_q)-p(B_q)$ times a common unit $s$. The two larger eigenvalues are evaluated numerically on each trial. Use the Arb-evaluated signed determinant product $F_q$ and the identity $m_{q,1}m_{q,2}m_{q,3}=s^3|F_q|$ for the lightest eigenvalue. This avoids subtractive loss when $F_E$ and $F_C$ are small. [Shell, selector, and product identity][absolute]

Start at the printed center $a=2.4518431564591534616914,\ b=-0.2594291257594691488139$, $s=74360441291581.585$ GeV. All nine seed masses fall within the independently published outward intervals. The mass window is the strict interval $1000<m<\sqrt{4\pi}v$ in GeV, with $v=7.60578745021003\times10^{14}$ GeV and ceiling $2.69618145105872\times10^{15}$ GeV. The earlier $a\simeq0.38291489$ branch is a distinct phase whose raw monomial spectrum already exceeds this ceiling in the earlier joint benchmark. At the full-weight endpoints here, $|a-a_0|<2.13\times10^{-9}$ radians for both prescriptions. [Physical-mass certificate][absolute] · [Earlier joint benchmark][joint]

Use $Y_i=8\pi^2/g_i^2=2\pi\alpha_i^{-1}$, hypercharge in GUT normalization, and $\ell=\log(\mu/(1\,\mathrm{TeV}))$. Reconstruct $v$ and the high vector $K=8\pi^2/g_{\rm diag}^2+\Delta_{\rm scalar}+\Delta_{\rm vector}$ at $u=1$ from the pinned unsplit calibration. This uses the inherited equal $g_5=g_{10}=2g_{\rm diag}$, $g_{\rm diag}=0.61964022962075\ldots$, with tree normalization $g_{\rm diag}^{-2}=g_5^{-2}+3g_{10}^{-2}$.

| Contribution in $Y$ units | $U(1)$ | $SU(2)$ | $SU(3)$ |
| --- | ---: | ---: | ---: |
| Tree | 205.641384895 | 205.641384895 | 205.641384895 |
| Scalar | −9.193356357 | −11.035133258 | −10.236182757 |
| Vector including finite term | 26.511744204 | 27.769376115 | 28.398192070 |
| $K$ | 222.959772742 | 222.375627752 | 223.803394207 |

In every open interval between thresholds the gauge equations are
$$
\frac{dY_i}{d\ell}=-b_i-\frac12\sum_j\frac{B_{ij}}{Y_j}
                +\frac{\sum_f D_{if}h_f}{16\pi^2},\qquad
h=(y_t^2,y_b^2,y_\tau^2).
$$
Use the source SM terms with continuous coupled one-loop running of $h$ in the active gauge background. Per active Dirac copy, $b_i$ gains $4I_i/3$, and $B_{ij}$ gains $I_i[4C_j+\frac{20}{3}\delta_{ij}C_A(i)]$. The indices $I_i$ include spectator multiplicity, and $C_1=3y^2/5$. The program constructs all three exact rational coefficient matrices before converting them to ODE input. At a mass threshold the gauge and light Yukawa coordinates are continuous. The experiment sets heavy Yukawa insertions and new finite matching constants to zero. [High-side calibration][joint] · [SM light flow][flow] · [Dirac coefficients, Eqs. 30–31 and 106–110][rge]

## Fixed-scale homotopy

Let $T=\log(v/(1\,\mathrm{TeV}))$, $\ell_k=\log(m_k/(1\,\mathrm{TeV}))$, and $\eta\in[0,1]$. The low flow includes $\eta(\Delta b,\Delta B)$ for every Dirac state with $\ell>\ell_k$. Set
$$
 A=\sum_k\Delta b_k(T-\ell_k),\qquad
 U=\sum_k\Delta b_k\min(T-\ell_k,0).
$$
The low-running residual is $R_\eta=K+(1-\eta)A+\eta U-Y_{\rm low}(v)$. At $\eta=0$ this is the original common-scale equation with all signed one-loop logs and two-loop SM running. At $\eta=1$ the below-$v$ logs come from the ODE and only the above-$v$ signed logs appear in the boundary term. The replay also recovers the signed one-loop gauge residual when the gauge two-loop terms are switched off.

For the two-sided comparison fix the auxiliary scale $Q=1.22089\times10^{19}$ GeV before varying $a,b,s$. Use $Y_{\rm ref}(Q)=K-b_{\rm all}\log(Q/v)$ with $b_{\rm all}$ including all nine Dirac states. It equals $(125.155452114,194.938772130,233.486990309)$. Run the effective diagonal theory from the current low state at $v$ to $Q$, activating any remaining heavy state at its own threshold. From $R_\eta$ subtract $\eta$ times the difference of this upward two-loop gauge run and its one-loop counterpart with the same state and thresholds. The latter is $Y_{\rm low}(v)-b_{\rm all}\log(Q/v)-U$. Thus the full-weight residual is exactly $Y_{\rm ref}(Q)-Y_{\rm up}(Q)$. On the numerical root the program also runs down from the prescribed value at $Q$ with the transported light Yukawas. The diagonal boundary extrapolation is fixed from $K$ and the all-active one-loop beta function. It serves as an auxiliary check of dependence on upper running. The actual product-group boundary needs an independent calculation. [Inherited scale convention][first] · [Broken-group inputs][joint]

To condition the root search, scale the two angles using the inverse Jacobian of $(\log|F_E|,\log|F_C|)$ at the seed and take the third coordinate as $\log(s/s_0)$. In those coordinates, whiten the Gauss–Newton Hessian of $\tfrac12 R_0^T R_0$ using the singular vectors and reciprocal singular values of $D R_0$. The scaled Jacobian is orthogonal at the seed. Phase offsets are applied to the high-precision decimal seed before evaluating the shell. Each step uses the previous solution, with the three negative determinant signs tracked throughout. The smallest sampled singular value of the scaled three-component Jacobian exceeds $0.20$ for both runs on the default grid.

## Numerical results at full weight

| Quantity | Low running | Two-sided diagonal reference |
| --- | ---: | ---: |
| $a$ (radians) | 2.451843154341332 | 2.451843154331155 |
| $b$ (radians) | −0.259429126606103 | −0.259429126039036 |
| $s$ (GeV) | $1.201849645\times10^{14}$ | $1.420797376\times10^{14}$ |
| $X_1,X_2,X_3$ (GeV) | $8.4975\times10^{12},1.5262\times10^{15},2.9351\times10^{15}$ | $1.0046\times10^{13},1.8043\times10^{15},3.4698\times10^{15}$ |
| $E_1,E_2,E_3$ (GeV) | $4.9286\times10^4,1.6108\times10^{14},4.1949\times10^{15}$ | $4.0955\times10^4,1.9042\times10^{14},4.9591\times10^{15}$ |
| $C_1,C_2,C_3$ (GeV) | $2.1687\times10^3,1.6884\times10^{14},2.0759\times10^{15}$ | $5.1047\times10^3,1.9960\times10^{14},2.4541\times10^{15}$ |
| Individual residuals $R_1,R_2,R_3$ in the archived run | $(1.42,-0.28,0.85)\times10^{-13}$ | $(0.99,-0.57,-0.85)\times10^{-13}$ |
| Full-weight residual at the unmoved seed | $(0.310852,2.689115,2.802216)$ | $(1.176157,5.327395,5.017942)$ |
| Ceiling crossing weight, $E_3$ | 0.0814296844 | 0.0557203597 |
| Ceiling crossing weight, $X_3$ | 0.8263868163 | 0.5918563797 |
| $X_3,E_3$ as multiples of the ceiling | $1.08862,1.55587$ | $1.28694,1.83931$ |

The sampled mass order relative to $v$ stays fixed along both paths. $X_2,X_3,E_3,C_3$ lie above $v$, and every sampled mass is above 1 TeV. The gauge couplings in the sampled endpoint flows satisfy $\max_i\alpha_i<0.090$. The mass cap is a separate condition on the bridge sector.

At full weight the raw running gauge pairs $(1,2),(1,3),(2,3)$ cross at $(6.353967,6.408388,6.481216)\times10^{14}$ GeV in the low-running case and at $(4.665617,5.659068,7.309254)\times10^{14}$ GeV in the two-sided case. These are distinct pair crossings. The matching tests use the prescribed vector boundary and thresholds. The results include the $Y_i$ at every crossing, at $v$ and, for the two-sided run, at $Q$. [Numerical data](results.json)

The original interval replay validates the old equation and its starting window. The new homotopy paths, their crossings, the local Jacobians, and the loss of the window are floating-point numerical evidence. Doubling the grid from 40 to 80 steps and changing from DOP853 to RK45 changes the masses by less than $4.2\times10^{-11}$ relatively at common nodes and the ceiling crossing weights by less than $4.1\times10^{-12}$. Evidence here is local to the prescribed $u=1$ torus component and the two chosen matching conventions. The actual-ordinate density statement in `dddd962e` is for the old matching and its tolerance event.

## Inputs still required by the four questions

- **Q1.** To turn this continuation into a physical prediction, the microscopic action must choose the actual zero or phase through its own dynamics and fix $s$ and all kinetic normalizations. The missing gauge inputs include the physical field-dependent bridge mass matrices and their derivatives along the canonically normalized scalar fields, the heavy Yukawa traces and light–heavy matching, mass-scheme conversions, finite two-loop decoupling including mixed, vector, scalar, Goldstone and ghost terms, and the actual $SU(5)\times SU(10)$ running and matching through the broken theory. The beta functions determine scale dependence of matching terms. Finite constants require independent matching amplitudes. The Higgs quartic, pole mass, electroweak scale and gravitational gauge terms also remain to be derived. [Original question and benchmark][questions] · [Signed mean obstruction in a separate prescription][mean]
- **Q2.** The massive bridge spectrum alone leaves the four-dimensional interacting chiral operator and Weyl measure, mirror exclusion, and a unique three-family index open. [Original four questions][questions]
- **Q3.** The light charged and neutral Yukawas, flavor mixing and the baryon-violating amplitudes or an all-order selection rule still need a common derivation. The pinned cubic Higgs response independently finds rank three and misses the light flavor inputs in its tested projections. [Cubic Higgs experiment][higgs]
- **Q4.** The Lorentzian helicity-two limit, Newton normalization and the positive vacuum scale need their own derivation from the same action. The fixed-prime-window gravity obstruction has distinct assumptions and remains conditional on them. [Prime-window Regge experiment][regge]

The number of original problems solved from the same microscopic action without posterior fitting remains **0/4**.

## Replay

The run uses Python 3.12, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0. Sources are fetched by immutable commit and checked by SHA-256 before use. For offline replay set `--pins DIRECTORY` with each source stored at its pinned commit ID and its path relative to `experiments/ch39-omega-research`.

~~~sh
python3 -B replay.py > replayed.json
python3 -B replay.py --method RK45 --rtol 3e-13 --steps 80 > refined.json
curl -fsSL https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/certificate.json -o seed.json
python3 -B verify.py replayed.json refined.json seed.json
python3 -B verify.py results.json refined.json seed.json
~~~

[absolute]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[joint]: https://github.com/the-omega-institute/trureturing-experiments/tree/8a755b4f6286576ebefb19c9dafa68983c4b4001/experiments/ch39-omega-research/standalone/ch39-cubic-joint-gauge-root
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[rge]: https://arxiv.org/abs/hep-ph/0211440
[first]: https://github.com/the-omega-institute/trureturing-experiments/tree/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic
[mean]: https://github.com/the-omega-institute/trureturing-experiments/tree/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/tree/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa
[regge]: https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
