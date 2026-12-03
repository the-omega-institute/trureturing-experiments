# 1 TeV gauge-input variation in the signed cubic-bridge test

At every fixed input in the Cartesian product of the three reported 1 TeV gauge intervals, the same probability law cannot give vanishing mean gauge residuals, measured Newton normalization, and nonnegative averaged local vacuum curvature in the pinned 19-site shell model. Exact mean gauge matching requires $\mathbb E b>1.48025$ for the dimensionless bare Newton coefficient. The gravity conditions require $\mathbb E b<1.000025$. Under those gravity conditions, $\max_i|\mathbb E H_i|>0.6227$ in units of $2\pi\alpha^{-1}$. Here $H$ is the high side plus heavy thresholds minus the evolved low side. The bound uses the fixed 49-point monic cubic on the 19-site Behrend shell, one-loop heavy thresholds, coupled light running and the pinned bare Regge and local heat terms. The common probability law can be any law on actual positive zeta ordinates. Each draw can have its own common mass unit, provided all nine positive masses are strictly between 1 TeV and $\sqrt{4\pi}v$. [Certificate](certificate.json) · [Replay](replay.py)

## Input provenance and correlated propagation

Antusch, Hinze and Saad report the GUT-normalized $\overline{\mathrm{MS}}$ inputs $g_1=0.467453\pm0.000027$, $g_2=0.63811\pm0.00003$, and $g_3=1.0583\pm0.0030$ at 1 TeV, with $g_1=\sqrt{5/3}g_Y$. The source reports marginal $1\sigma$ uncertainties using 2024 PDG data. The domain is the closed box $[0.467426,0.467480]\times[0.63808,0.63814]\times[1.0553,1.0613]$ with Yukawas fixed to the pinned light-flow centers $(y_t,y_b,y_\tau)=(0.8616,0.01401,0.010101)$. The estimate holds pointwise in the input box. [Original Table 2][inputs] · [Pinned light flow][flow]

Take $Y_i=8\pi^2/g_i^2$ at 1 TeV, the pinned scalar threshold vector $S$, $L=(115,-333,218)$, $w=(5,3,-8)$, and $\epsilon=E_3(1-2/(4\gamma^2+1))$. The reference fit gives
$$
z=\frac{L\cdot(Y-S)+2-804\log\epsilon}{42},\qquad
t=\frac{w\cdot(Y-S)+3-63z}{67},\qquad
g_{\rm low}=\frac{e^z}{\sqrt2},\quad v=1000e^t\ \mathrm{GeV}.
$$
The scale equation uses $w\cdot V(z)=63z-3$ for the pinned vector thresholds. The bare coefficient is $b=\kappa(\gamma^2+1823/60)$, where $\kappa=(4\pi/(3\sqrt5))(v/(M_Pg_{\rm low}))^2$ and $M_P=1.22089\times10^{19}$ GeV. The propagated ranges are $8.03\times10^{13}<v/\mathrm{GeV}<7.09\times10^{15}$ and $1.95068\times10^{-12}<\kappa<1.715\times10^{-4}$. [High-side and heavy matching][matching] · [Bare response and sensitivity][regge]

## Signed bounds over all actual ordinates

With $Q=L/804-w/16$ and $\delta=Y^{\rm coupled}(v)-Y^{\rm one\,loop}(v)$, the signed projection is $Q\cdot H=T_g-f$. Here $T_g=-\log\epsilon-Q\cdot\delta$ and $f=\ell_X-(109\ell_E+159\ell_C)/268$, with $\ell_j=\log|F_j|/3$ for the pinned cubic determinants. The replay bounds $T_g>7.1025$ using first-exit tubes for the projected correction along the six-state coupled flow. Eight strong-input subintervals cover its full sourced interval. The determinant calculation through height $2{,}400{,}000$ proves $f-2b<4.142$ using the common lower bound on $\kappa$. It checks 4,527,553 ordinates. The largest upper endpoint of the finite interval bounds occurs at ordinal 18,139. [Original signed projection][original] · [Certificate](certificate.json)

Above the cutoff the per-draw window $1000\ \mathrm{GeV}<m<\sqrt{4\pi}v$ gives $f<\log(\sqrt{4\pi}v/(1000\ \mathrm{GeV}))$. In each coordinate $Y_i$ and $\log\epsilon$, the derivatives of $t$ and $t-z$ have the same sign and $|\partial t|<|\partial(t-z)|$. Once $4b>1$, the derivative of $t-2b$ has the opposite sign to the derivative of $t$. Maximizing the mass-cap expression therefore uses the corner with smallest $v$ and $\kappa$, the lower chord response $\epsilon(14)$, and the lower tail height. This gives $f-2b<3.903$ on the tail. Consequently the all-height bound is $Q\cdot H>2.9605-2b$. [Physical mass window][matching] · [Chord monotonicity][central]

The pinned parity-even local heat prescription with zero bare volume and zero absolute tree vacuum energy gives $B\ge223X^2-DX$ and $|A|\le(404/6)X$, where $X=(Q_{\rm cutoff}/M_P)^2$ and $Q_{\rm cutoff}$ is the proper-time regulator's energy scale. For $g_5=g_{10}=2g_{\rm low}$ the positive volume mass trace is
$$
D=1506(v/M_P)^2+3(72+99)(2g_{\rm low}v/M_P)^2,\qquad
g_{\rm low}v<5.3\times10^{14}\ \mathrm{GeV}.
$$
Under $\mathbb E B\le0$, the quadratic lower bound gives a finite second moment for $X$. Jensen's inequality then gives $\mathbb E X\le(\sup D)/223$. With $K_{\rm ind}=A/(2\pi)$, this yields $|\mathbb E K_{\rm ind}|<2.5\times10^{-5}$ for arbitrary cutoff laws, including those correlated with height. Measured Newton normalization sets $1=\mathbb E b+\mathbb E K_{\rm ind}$. The signed bound then yields $Q\cdot\mathbb E H>0.96045$. Since $\|Q\|_1=310/201$, at least one signed mean component has absolute value greater than $0.6227$. [Heat inequalities][heat]

## Counterexample to carrying over the central constants

At actual ordinal 4,847 and the sourced corner $g=(0.467426,0.63814,1.0553)$, the same fit gives $v\simeq8.03217\times10^{13}$ GeV and $b\simeq5.491\times10^{-5}$. A common unit of about $2.25583\times10^{10}$ GeV puts all nine masses above 1 TeV and below $2.92\times10^{11}$ GeV. The original single-projection margin $L\cdot H/804-1.06(1.27-b)$ is in $(-0.513,-0.508)$. The original signed-pair margin $Q\cdot H+4(b-1)-0.988$ is below $-0.729$, and $f-4(b-1)>7.1250$ exceeds the old upper bound 6.25. [Central-input certificates][central] · [Signed pair at the central inputs][original]

## Evidence and replay

Run from this directory with network access, Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

The replay verifies SHA-256 digests for scripts fetched at fixed public commits. It regenerates the dyadic boxes and full-strip counts through height 40,000 and checks their SHA-256 digest against the previously certified sequence. Above 40,000 it downloads the three public Platt tables and checks their published checksums, uses the certified $2^{-102}$ height error, checks the ordinal sequence, and independently confirms the full-strip count at 2,400,000 with FLINT. The evidence is a conditional written proof with directed interval arithmetic. [Platt’s data specification][platt] · [Published checksums][hashes] · [Numerical certificate](certificate.json)

The bound concerns Q1 gauge thresholds jointly with the Q4 local Newton and vacuum terms in the pinned model. The microscopic choice of scales and thresholds, the Higgs predictions, the interacting chiral index, the light flavor and baryon operators, and the Lorentzian helicity-two limit still require derivations. Same-action closure remains $0/4$. [Original four questions][questions] · [Pinned research map][map]

[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[matching]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/replay.py
[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget/README.md
[central]: https://github.com/the-omega-institute/trureturing-experiments/blob/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates/README.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[platt]: https://www.lmfdb.org/zeros/zeta/Reliability
[hashes]: https://beta.lmfdb.org/data/riemann-zeta-zeros/md5.txt
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/922710c051722190bc2a6c31150f900aed569464/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L585-L591
[map]: https://github.com/the-omega-institute/trureturing-experiments/blob/27970dc57044b349b350fc509e24fb41fd0a951d/experiments/ch39-omega-research/README.md#统一问题研究图谱
