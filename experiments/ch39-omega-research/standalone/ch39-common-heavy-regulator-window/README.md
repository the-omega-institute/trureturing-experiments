# Common proper-time resolution of the cubic locking spectrum

At each actual positive Riemann zero, retain the nineteen-point Behrend-shell cubic phase, the three-family sextic locking spectrum and the matched Higgs of the published one-loop `SU$5$ × SU$10$` bridge. At its central gauge inputs, the signed volume moment has exactly one positive zero, with $1.6322407<Q_*/v<1.6322418$. A common hard cutoff at or above the heaviest charged threshold $\sqrt{12}\,v$, or the largest physical mass $\sqrt{48}\,v$, gives a strictly negative effective cosmological coefficient at positive Newton normalization. The proof uses the fixed-background signed determinant, with zero bare volume term and zero absolute tree vacuum energy at the locked vacuum. A free bare Einstein term can set Newton's coefficient but cannot change this sign. The evidence consists of a conditional written proof, exact counts and directed Arb inequalities. [Spectrum and heat signs][spectrum] · [Cutoff laws at 463fbc72][mixtures] · [All-actual-zero Regge proof][regge]

## The sign change

Set $y=(Q/v)^2$, $c_i=m_i^2/v^2$, and $E_j(s)=\int_1^\infty e^{-st}t^{-j}\,dt$. Combine multiplicities in the signed $g_i$. Define
$$
F(y)=\sum_i g_i E_3(c_i/y),\qquad V(y)=y^2 F(y),\qquad H(s)=\sum_i g_i e^{-c_i s}.
$$
The matched signed census has $\sum g_i=446$, positive total $656$, negative magnitude $210$, and massless total $-61$. At fixed $v$, with $M_P=G_{\rm meas}^{-1/2}$, the matter contribution to the local density is $-v^4V(y)/(32\pi^2)$. With measured Newton normalization, the dimensionless cosmological coefficient is $- (v/M_P)^4 V(y)/(4\pi)$. Before normalization, the corresponding inverse Einstein coefficient $K=b+K_{\rm ind}$ multiplies $M_P^2/(16\pi)$ in the Einstein term. If $0<K<\infty$, dividing by $K^2$ in $\Lambda G_{\rm eff}$ preserves the sign. Averaging with a common positive probability law replaces $V$ and $K_{\rm ind}$ by their means. An infinite second moment gives $\mathbb EV=+\infty$, by the quadratic bound below, and supplies no finite volume coefficient. The argument fixes one ordinate throughout each computation. [Local action normalization][spectrum] · [Mixture integral and convergence][mixtures]

For a first bound, $0\le 1/2-E_3(s)\le s$ gives
$$
F(y)\ge 223-\frac{\sum_{g_i>0} g_i c_i}{y}.
$$
The central and nearby spectra have $\sum_{g_i>0}g_i c_i<2300$. A bound independent of the vector and Dirac masses follows by retaining the 299 positive scalar degrees of freedom and the 24 massless gauge polarizations. The positive scalar mass sum in units of $v^2$ is exactly 1506, including the Higgs color partner. Drop the positive massive vectors and bound each negative term below by $g_i/2$. This gives
$$
F(y)\ge 56.5-1506/y\ge25.125\qquad(y\ge48).
$$
The second inequality applies to arbitrary shifts of the gauge and bridge Yukawa parameters that preserve this scalar mass pattern and field census. In that class $Q\ge m_{\max}$ implies $y\ge48$, even when a vector or a Dirac mode becomes the largest mass. The bound leaves the viability of the underlying one-loop fit and the identity of its vacuum under large shifts to independent checks.

For the exact transition, $V(y)=\int_{1/y}^\infty s^{-3}H(s)\,ds$ and $V'(y)=yH(1/y)$. Write $c_X,c_Y$ for the squared masses of the two Dirac groups and $c_-,c_T$ for the lighter mixed vector and the 75 pure target vectors. The negative massive weights are $-36,-84$, respectively at $c_X,c_Y$. For $y\le1/10$, all positive massive exponents satisfy $c_i\ge c_->0$ and
$$
H(1/y)\le -61+656\exp(-10c_-)<0 .
$$
For $y\ge1/10$, the numerator $y^2(d/dy)H(1/y)$ has a strictly positive contribution from pairing $225c_T e^{-c_T/y}$ with $-36c_Xe^{-c_X/y}$, since $c_T<c_X$ and $225c_T>36c_X$. Pair $36c_-e^{-c_-/y}$ with $-84c_Ye^{-c_Y/y}$. Here $c_Y<c_-$, and $36c_-e^{-10(c_--c_Y)}>84c_Y$. All other massive terms contribute positively. Consequently $H(1/y)$ crosses zero exactly once on the way to its ultraviolet limit of 446. The continuous extension gives $V(0)=0$. The function $V$ decreases to its negative minimum and then increases to infinity. Therefore $F$ has exactly one positive root $y_*$, is negative below it, and is positive above it.

The certificate uses the full-strip counts $N(14.13)=0$, $N(14.14)=1$ and the enclosed first ordinate. The rational phase response is positive and increasing, as checked by exact polynomial root counts. With $u(\gamma)=1-1/[2(\gamma^2+1/4)]$, the first ordinate and $u=1$ enclose the allowed response at every actual height. This uses the height formula directly. The identification of that formula with the phase of the original raw quotient uses the frozen critical-line result. Directed intervals for the matching and the heat functions cover the entire response range. The root itself is defined by $V(y_*)=0$ on the increasing branch. [Frozen critical-line declaration][rh] · [Hash-pinned response and height certificate][regge] · [Replay](replay.py)

| Quantity at central gauge inputs | Certified value or enclosing interval |
| --- | --- |
| Locking scale $v$ | $7.60578\times10^{14}<v/\mathrm{GeV}<7.60580\times10^{14}$ |
| Lightest heavy multiplets | Three Dirac copies each of $(3,2)_{1/6}$ and $(1,1)_1$, with equal mass $m_Y=\epsilon\lvert x_a\rvert v$ and $4.687\times10^{10}<m_Y/\mathrm{GeV}<4.690\times10^{10}$ |
| Lightest heavy vector | $0.94850<m_-/v<0.94851$ |
| Higgs color partner and lightest massive locking scalar | $v$ and $\sqrt{5-\sqrt{13}}\,v$ |
| Other Dirac multiplet and largest charged threshold | $1.33747<m_X/v<1.33749$ and $\sqrt{12}\,v$, respectively |
| Largest physical mass | Neutral locking scalar $m_{\max}=\sqrt{48}\,v\in(5.269,5.271)\times10^{15}\,\mathrm{GeV}$ |
| Unique positive root at every height | $2.664210<y_*<2.664213$, $1.6322407<Q_*/v<1.6322418$ and $0.2355936<Q_*/m_{\max}<0.2355939$ |
| Root at ordinal 7003 | $2.66421114082<y_*<2.66421114084$ |

Thus $Q_*/m_Y\simeq2.65\times10^4$. A hard cutoff can pass the lightest heavy multiplets, the lightest vector, or the Higgs color partner while the volume readout is still positive. Here passing a mass means $Q\ge m$. In a proper-time gauge threshold the response at $Q=m$ is still damped, and recovering its ultraviolet logarithmic slope requires $Q\gg m$. [Bridge representations][magnetic] · [Spectrum and threshold indices][spectrum]

## Positive mixtures and the milli-electronvolt retuning

Let $M=-\min_{y>0} V(y)$. At central inputs the certificate gives $80<M<82$, $V(12)>16500$, $V(48)>426600$, and strict increase for y above the positive root. If $\mathbb EV\le0$ and $a>y_*$, then
$$
V(a)\,\Pr(y\ge a)
\le \mathbb E[|V(y)|\,\mathbf1_{0<y<y_*}]
\le M\,\Pr(0<y<y_*).
$$
The largest possible weight at $y\ge a$ is $M/(M+V(a))$, attained at the atom pair consisting of the minimum of $V$ and the point $a$. The sharp formula gives weights below $0.00495$ at the largest charged threshold and $0.000193$ at the maximum mass. In the proper-time representation the multiplier at $t=1/m^2$ is exactly $\Pr(y\ge m^2/v^2)$. The magnitude of the derivative of the half-kernel with respect to log mass is $\mathbb E[e^{-c/y}]$. Splitting the expectation at $y=5$ for $c=12$, and $y=9$ for $c=48$, bounds these responses by $0.161$ and $0.017$, respectively, when $\mathbb EV\le0$.

A small probability at a low cutoff cannot offset a typically mass-resolving cutoff. If the entire law is split between $0<y\le\eta<y_*$ and $y\ge a$, the bound $V(y)\ge-105y^2$ strengthens the ratio to $105\eta^2/(V(a)+105\eta^2)$. For the earlier retuned range $Q^2/M_P^2<10^{-61}$, the central scale gives $\eta<2.58\times10^{-53}$, $Q/m_Y<8.3\times10^{-23}$ and a maximum possible weight at $y\ge48$ below $1.7\times10^{-109}$ in this two-range model. At central masses, a two-atom law with weight $10^{-4}$ at $y=48$ and the rest at $y=1.71$ gives $\mathbb EV<-37$. Choosing $b=1-\mathbb EK_{\rm ind}$ gives measured Newton with $|b-1|<10^{-7}$. It has positive local vacuum coefficient and some high support. The weight bounds quantify what that support contributes. The gauge test below applies to this law too. [Prior ordinal-7003 retuning][regge] · [Directed certificate](certificate.txt)

The earlier retuning used a relative weak input shift of about $-5.2\times10^{-9}$ to move the original Regge normalization, while keeping the `MS-bar` gauge equations and using a separate gravitational $Q$ in the meV range. `MS-bar` itself has no physical hard cutoff restricting the appearance of its heavy threshold logs. The common physical cutoff is an additional hypothesis tested here. The replay allows the three input couplings to vary independently by relative $6\times10^{-9}$ and recomputes the `MS-bar` spectrum. This interval contains the stated retuning and yields $2.65<y_*<2.68$ and the same mass-resolution sign. The input box is an explicit deterministic stability test. The tabulated marginal widths are wider and carry scheme and scale conventions. Neither the interval nor the sign is a statistical estimate of curvature. [Gauge input table][gauge] · [Regge and Newton sensitivity][regge]

## A finite proper-time gauge model

Take the same hard cutoff in the background-field $F^2$ coefficient, using four-dimensional massive operators on the fixed vacuum. Specify the light-sector infrared subtraction by $e^{-\mu_0^2t}$ at $\mu_0=1\,\mathrm{TeV}$, and use the zero-momentum massive thresholds. In units of $2\pi A_i=8\pi^2/g_i(\mu_0)^2$, this finite matching prescription is
$$
T_i=\frac{8\pi^2}{g_{\rm low}^2}
 +\frac{b_i^{\rm light}}2 E_1(\mu_0^2/Q^2)
 +\frac12\sum_{j\,\mathrm{heavy}}\beta_{ij} E_1(c_j/y).
$$
This specifies the subtraction, the common tree coefficient, and the treatment of the input numbers as matching targets. A heavy eigenblock contributes $\int_{Q^{-2}}^\infty e^{-m_j^2 t}dt/t$ times its four-dimensional heat coefficient. The $\beta_{ij}$ are $1/6$ times the real scalar index, $4/3$ times the complex Dirac index and $-7/2$ times the real broken-vector index, with Goldstones and ghosts included in the latter. The axial, each mixed and pure-target index vectors are $(0,2,3)$, $(5,3,2)$ and $(25,25,25)$. The matched Higgs triplet has real index $(2/5,0,1)$. The light coefficient is $(41/10,-19/6,-7)$. The sum of light and heavy beta coefficients is $-589/6$ in every branch. The two quadratic scalar roots have the same index and both appear. This specifies one finite scheme with no independent nonuniversal kinetic counterterms. A full momentum-subtraction computation or additional microscopic threshold operators would have their own matching equations. [Source gauge matching][matching] · [Physical charges][magnetic] · [Pinned vector indices][vector]

For the fixed masses and its `MS-bar` targets, take $L=(115,-333,218)$, which annihilates the common kinetic term and the light beta vector. Put $P(y)=\tfrac12\sum_j (L\cdot\beta_j) E_1(c_j/y)$ and $T_L=\sum_i L_i 8\pi^2/g_i(\mu_0)^2$. The four-dimensional result at $y\to\infty$ has $P(\infty)=T_L+2$, since $\sum_j L\cdot\beta_j=0$ and the source's finite `MS-bar` vector term projects to $-2$. The light scale and the universal tree coefficient disappear from this projection. The interval certificate proves at all positive $y$
$$
P(y)-T_L+V(y)/20>5.
$$
This is checked for the central spectrum and for the $6\times10^{-9}$ input box with masses re-matched in `MS-bar`. Below $1/8$ discard terms with positive projected weights and bound the negative terms by their values at $1/8$. On $[1/8,16]$ the replay covers seven dyadic intervals with 256 rational steps each. The log derivative of $E_1(c/y)$ is $e^{-c/y}$, giving a one-sided interval bound using the negative projected weights. Monotonicity of $V$ on each side of its minimum bounds the volume term by the appropriate endpoint, or by the certified global lower bound around the minimum. Above $16$, write $E_1(s)=-\gamma_{\rm E}-\log s+\delta(s)$ with $0\le\delta(s)\le s$. The projected negative weights contribute an error of at most $6000/y$, and $V(y)\ge223y^2-2300y$. The resulting lower bound increases on this tail.

For any common positive cutoff law and finite volume with $\mathbb EV\le0$, the inequality gives $\mathbb EP>T_L+5$. Thus these masses and gauge targets cannot yield a simultaneous matching and nonnegative volume readout in this finite prescription, even if the bare Einstein coefficient is chosen freely. The conclusion also holds with a fixed additive gauge conversion equal to the source's projected finite vector term $-2$ at every cutoff. The projection respects arbitrary mixtures of the hard kernel because the signed massive projection is bounded at both endpoints, and the common and light terms cancel before averaging.

Changing the matching scheme and fitting the spectrum again can change the result at cutoffs below full resolution. A certified example uses ordinal 7003, the same shell response and field content, the finite prescription above without an additive conversion, and $y=1$. Fix $\epsilon$ by that ordinate and vary $g_{\rm low}, |x_a|,v$. At fixed $g_{\rm low}$, the $L$ projection is strictly increasing in $|x_a|>0$ because its Dirac part is $402[E_1(c_X/y)-E_1(c_Y/y)]$ with $c_Y=\epsilon^2c_X$. The checker brackets its solution in $1.050<|x_a|<1.053$ for $0.586\le g_{\rm low}\le0.588$. The projection $W=(5,3,-8)$ gives the light integral because $W\cdot b^{\rm light}=67$. Its solution for $v$ is unique there. After these eliminations the weak residual changes sign at the two coupling endpoints. The two projections and the weak component are independent, so continuity gives an exact solution of the three finite gauge equations. It has $1.02\times10^{15}<v/\mathrm{GeV}<1.05\times10^{15}$. With $b=1-K_{\rm ind}$, it gives $10^{-16}<\Lambda G<4\times10^{-16}$ and $|b-1|<3\times10^{-7}$. This fit changes the physical masses, supplies $b$ by Newton matching, and has $Q=v<m_{\max}\$. It establishes joint coefficient compatibility in the specified finite model when the original mass values and full resolution are relaxed. [Directed existence certificate](replay.py)

## Curvature and the original four questions

The expansion holds the Higgsed background fixed and computes the parity-even local volume and Einstein coefficients at one loop on an external metric. A loop-shifted stationary vacuum would require solving the scalar and metric equations together, then recomputing the Hessian and the absolute tree energy there. Higher curvature operators, nonlocal light-field terms, curvature couplings, and the validity of the derivative expansion at the proposed saddle remain to be controlled. For example, an Einstein-only maximally symmetric ansatz would impose $R=4\Lambda$. At $Q=\sqrt{48}\,v$ with measured Newton normalization the dimensionless scale $|R|/v^2$ in that ansatz is about $5\times10^{-4}$, much larger than $m_Y^2/v^2\simeq3.8\times10^{-9}$. The coefficient calculation supplies neither the saddle nor an observational comparison. Changes to the fixed field content, the vacuum, the additive volume term, or the microscopic gauge or gravitational operators require new proofs. [Local action and nonminimal curvature terms][spectrum]

1. Gauge and Higgs. The spectrum-wide sign test and two gauge prescriptions use a specified one-loop bridge and Higgs portal. Their microscopic derivation, higher-loop matching and the light Higgs mass and scale remain open.
2. Chiral families. The three chiral copies are part of the census. The interacting chiral measure and selection of that count remain open.
3. Flavor and proton stability. The heavy degeneracies do not determine light Yukawas, neutrino masses, mixing, CP violation or a proton selection rule.
4. Gravity and vacuum energy. The sign obstruction is at fixed spectrum and zero offsets with the common regulator hypotheses above. The mechanism selecting a regulator, a derivation of the Einstein and volume terms, Lorentzian massless spin-two propagation, and a controlled curved vacuum remain open.

The four outcomes still require a single microscopic action with independently derived inputs and no posterior fit. [Original questions][questions]

## Reproduce

Run the following with Python 3.12, python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.4 and SymPy 1.14.0.

```sh
python3 -B replay.py
```

The replay hash-checks eight files from immutable public commits before loading them. It checks exact scalar and group inputs, full-strip zero counts, directed bounds for all heights, common-cutoff inequalities and the finite-model existence proof. Use `--pins DIRECTORY` to read the same inputs locally under the filenames in the replay and the pinned Regge manifest. The proof and executable certificate apply under the stated model hypotheses. The main proof and physical coefficient claims are at the written and directed-arithmetic evidence levels. [Executable certificate](replay.py) · [Recorded output](certificate.txt)

[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[mixtures]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md
[spectrum]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[matching]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/replay/ch39-locking-coupling-match.py
[magnetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[vector]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-locking-vector-spectrum.py
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[gauge]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
