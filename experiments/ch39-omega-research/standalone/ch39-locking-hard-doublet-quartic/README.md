# Hard weak-doublet quartic on the fixed locking branch

At the six original actual zeta zeros, the fixed $SU(5)\times SU(10)$ locking action gives a one-loop bosonic zero-momentum threshold
$$
0.12037069439885 < \Delta\lambda_{\rm hard}(v) < 0.12037069439886 ,
\qquad V \supset \lambda(h^\dagger h)^2.
$$
Here $v\simeq 7.606\times10^{14}\,\mathrm{GeV}$, with the original equal high gauge couplings and canonical tree kinetic terms. The threshold is the analytic quartic after subtracting the complete light-vector term in Landau gauge and $\overline{\mathrm{MS}}$. The evidence consists of the written derivation below, exact characteristic polynomials and directed Arb enclosures. The five-term potential, fundamental portal, and gauge calibration to the original 1 TeV inputs are specified model inputs. The replay uses the original cubic response of the 19-point shell and adds no Higgs fit. [Fixed action and normalization][action] · [Pinned cubic response][cubic] · [Quadratic coefficient][quadratic]

## Scalar determinant

Let $E=\wedge^2\mathbb C^5$, $P=\Pi_{\wedge^2 C}$ for the color plane $C$, $Q=I-P$, and $K_k u=u\wedge e_k$. Put $x=h^\dagger h$, $t=x/v^2$, $r=\mu/v$, and $h=\sqrt x\,e$ for a unit vector $e$ in the weak plane. One may take $e=e_4$ in one-based coordinates. The portal is $\frac12\sum_k\|XK_kh\|^2$. All its residuals vanish at $X=vP,Y=vQ$ because $PK_ke=0$. The five locking residuals also vanish there, so every point on the ray is a stationary point of the full displayed tree potential. There is zero tree relaxation of the massive locking coordinates along this ray. A one-loop shift of those coordinates changes the potential along it at two-loop order. [Fixed tree action][action] · [Canonical quadratic form][quadratic]

In units $v=1$ let $A=J^{\mathsf T}J$, where $J$ is the Jacobian of the five locking residuals including the sextic square. Use canonical real fields, so physical complex variations are $(U,Z,H)/\sqrt2$. The portal residual has linear variation proportional to $\sqrt t\,L(U,Z)+R(H)$, where $L(U,Z)=(UK_ke)_k$, $R(H)=(PK_kH)_k$. The Hessian in units of $v^2$ is
$$
\mathcal M_S(t)=
\begin{pmatrix}
A+t L^{\mathsf T}L/2 & \sqrt t\,L^{\mathsf T}R/2\\
\sqrt t\,R^{\mathsf T}L/2 & R^{\mathsf T}R/2
\end{pmatrix},\qquad R^{\mathsf T}R/2=I_6\oplus0_4 .
$$
The six color-partner directions participate in the determinant. The replay forms twice the Hessian on each 205-dimensional realification. It splits the matrices using the union of the supports of the constant, $\sqrt t$ and $t$ coefficients. Each block determinant is even in $\sqrt t$, so substitution and factorization over the rationals give the following complete scalar characteristic polynomial.

| Factor in the squared-mass variable $z$ | Multiplicity |
| --- | ---: |
| $z$ | 116 |
| $z-2,\ z-4,\ z-6,\ z-12,\ z-48$ | $60,\ 49,\ 48,\ 8,\ 1$ respectively |
| $z^2-10z+12$ | 12 |
| $z-6-t/2,\ z-10-t/2$ | $42,\ 14$ respectively |
| $z^2-(7+t/2)z+6+3t/2$ | 6 |
| $z^2-(10+t/2)z+12+3t/2$ | 12 |
| $z^2-(14+t/2)z+24+3t/2$ | 6 |

The total degree is 410. The 116 identically zero eigenvalues include the Goldstones and contribute zero. All other scalar squared masses are positive near $t=0$. The varying quadratic factors include mixing of zero locking modes with the color partner. [Exact block computation](replay.py)

## Vector determinant and light subtraction

For Hermitian generators normalized by $2\operatorname{tr}(T_iT_j)=\delta_{ij}$, the ordinary kinetic term adds $t a D$ to the dimensionless source block, with $a=g_5^2$, $b=g_{10}^2$, and $D_{ij}=e^\dagger\{T_i,T_j\}e$. In the locking blocks the off-diagonal source–target entry is $-\sqrt{s a b}$, where $s=3$ for the unbroken algebra and $s=1$ for its complement. These two singular values squared come from projecting the exterior-square lift onto the $P,Q$ blocks. The replay checks both exterior-square Grams and verifies that $D$ has zero entries between the sectors. Diagonalizing $D$ in each and rotating the paired target basis by the same orthogonal matrix gives
$$
z^2-(3a+b+a k t)z+(3-s)ab+abkt ,
$$
where $k$ is an eigenvalue of $D$. The pairs $(s,k)$ and real multiplicities are $(3,0):9$, $(3,1/2):2$, $(3,4/5):1$, $(1,0):6$, and $(1,1/2):6$, respectively. The 75 unpaired target directions add $(z-b)^{75}$. This accounts for all 123 vector modes. [Locking normalization and vector masses][vectors]

For one real scalar use $F_c(z;r)=z^2[\log(z/r^2)-c]$ with $c=3/2$. For each vector eigenvalue use $c=5/6$ and spin weight 3. Both formulas have the common prefactor $v^4/(64\pi^2)$. In Landau gauge on a constant background the longitudinal and Faddeev–Popov determinants are field independent, and the scalar Hessian includes the Goldstones. In a background $R_\xi$ gauge that cancels the gauge–scalar kinetic mixing, gauge invariance gives $V_{\rm tree}''\,G=0$ on this stationary tree ray, where $G$ maps generators to orbit tangents. For each broken generator eigenmode the added Goldstone squared mass and the longitudinal and ghost squared masses are all $\xi M_V^2$. Their real determinant weights $1,1,-2$ cancel. The vector constant $5/6$ follows from retaining the $d-1$ transverse multiplicity through ultraviolet pole subtraction in $\overline{\mathrm{MS}}$. This cancellation uses tree stationarity and the specified gauge fixing. The potential away from that ray and a physical Higgs pole require their own consistent matching prescriptions. [Effective potential conventions][martin] · [Gauge dependence and poles][pole]

Of the 12 vector modes massless at the origin, nine stay massless. Three acquire $m_j^2=k_j x+O(x^2/v^2)$, with $k_W=g_{\rm low}^2/2$ twice and $k_Z=4g_{\rm low}^2/5$ once. The light source fraction is $b/(3a+b)$ and $g_{\rm low}^{-2}=g_5^{-2}+3g_{10}^{-2}$. The locked hypercharge convention is $g_Y^2=3g_{\rm low}^2/5$, so $k_Z=(g_{\rm low}^2+g_Y^2)/2$. The EFT with these tree couplings reproduces the entire contribution at order $x^2$,
$$
V_{\rm light}^{(1)}(x)=\frac{3x^2}{64\pi^2}\sum_{j=W,W,Z}k_j^2
      \bigg[\log\!\frac{k_j x}{\mu^2}-\frac56\bigg].
$$
Writing it as $x^2[A_L\log t+B_L(r)]$ gives $A_L\simeq0.00079818729648831$ and $B_L(1)\simeq-0.00177185712024050$. The unsubtracted second derivative in $x$ diverges at zero. Subtracting the entire light expression cancels the logarithm and its finite companion. Corrections to the light eigenvalues contribute $O(v^4t^3|\log t|)$. The positive-at-origin roots retain their shifts from mixing with the light vectors. The tree light scalar potential on this branch is flat, so its massless determinant at this order supplies zero.

## Finite coefficient and scale dependence

For a positive-at-origin eigenvalue $z(t)=z_0+p t+q t^2+O(t^3)$, the analytic coefficient is $F_c'(z_0;r)q+F_c''(z_0;r)p^2/2$. The factors in the two characteristic polynomials determine every $p,q$. For $z^2-(S+d t)z+K+e_1 t$ they obey
$$
(2z_0-S)p=d z_0-e_1,\qquad (2z_0-S)q=p(d-p).
$$
The quadratic roots at $t=0$ are distinct within each factor. Multiplying the Taylor coefficient by each multiplicity and spin weight and dividing by $64\pi^2$ gives the dimensionless coefficient of $x^2$. The first-order coefficient in $t$ independently reproduces the published mass response. The following strict enclosures hold for every zero with index 11485 through 11490, each evaluated individually.

| Quantity | Strict enclosure |
| --- | --- |
| Scalar quartic at $\mu=v$ | $(0.05969869162304,\ 0.05969869162305)$ |
| Hard vector quartic at $\mu=v$ | $(0.06067200277581,\ 0.06067200277582)$ |
| Combined hard quartic at $\mu=v$ | $(0.12037069439885,\ 0.12037069439886)$ |
| Combined quadratic at $\mu=v$, in units of $v^2$ | $(1.35818114235459,\ 1.35818114235460)$ |
| $\mu_*/v$ where the isolated quadratic contribution vanishes | $(1.74582583379885,\ 1.74582583379887)$ |
| Combined hard quartic at $\mu_*$ | $(0.05301343071128,\ 0.05301343071131)$ |

The scalar and vector squared-mass trace moments $[t^2]\operatorname{tr}\mathcal M^2$ are $20$ and $(66/25)g_5^4$, respectively. The light-vector moment is $(57/50)g_{\rm low}^4$. Thus at fixed tree inputs the hard quartic satisfies
$$
\Delta\lambda_{\rm hard}(\mu)=\Delta\lambda_{\rm hard}(v)
 -\frac{20+3[(66/25)g_5^4-(57/50)g_{\rm low}^4]}{32\pi^2}\log(\mu/v).
$$
The magnitude of the slope is about $0.12087924483904$. The corresponding quadratic slope divided by $v^2$ is $-[566+(432/5)g_5^4]/(32\pi^2)$, giving the isolated root in the table. The replay also uses the exact monotonicity of the cubic response to evaluate a phase enclosure over $0\le u\le1$. The entire image of the original equal-coupling calibration lies inside its published scale window $(7.59,7.63)\times10^{14}\,\mathrm{GeV}$. Over that phase image, $\Delta\lambda_{\rm hard}(v)\in(0.1203,0.1205)$ and $\Delta\lambda_{\rm hard}(\mu_*)\in(0.0529,0.0532)$. These bounds cover the prescribed one-loop arithmetic. [Interval certificate](certificate.json)

## Renormalization and scope

The symmetries allow an independent local $(h^\dagger h)^2$ operator. The nonzero bosonic trace moment gives a quartic divergence on the ray, and the full and EFT projected counterterms have the running difference shown by the hard logarithm in this truncation. This fixes a subtraction and leaves a finite renormalized coefficient to be matched. With the literal flat tree branch used for the loop calculation, a finite term of formal one-loop order adds directly to the projected quartic. In a common normalization one has $\lambda_{\rm EFT}(\mu)=\lambda_{\rm full,W}(\mu)+\Delta\lambda_{\rm hard}(\mu)+\Delta\lambda_{\rm other}(\mu)$ at the stated order. Choosing $\lambda_{\rm full,W}(v)=0$ is a boundary condition. Finite redefinitions transfer a constant between $\lambda_{\rm full,W}$ and the threshold, leaving the matched sum invariant. The mass coefficient has its own allowed local operators and independent finite matching. Transporting fixed boundary data to $\mu_*$ requires their running. Setting them afresh to zero there changes the boundary data. The zero of the isolated quadratic fixes only one scale in this determinant calculation.

The displayed coefficient uses the canonical tree field. Field matching multiplying a vanishing projected tree potential contributes at higher loop order about this branch. Adding sizable tree terms, additional portals, or Higgs-dependent Yukawas calls for their tree and loop matching, including any change to the scalar Hessian and the locking vacuum. The specified $X,Y$-only bridge masses have a constant direct one-loop fermionic determinant on this ray. The 21 lighter Dirac components have a separate mass scale of about $4.69\times10^{10}\,\mathrm{GeV}$ in the original cubic calibration. Gauge charges and any other interactions of those fields belong in the intermediate EFT and its decoupling. A pure SM extrapolation gives a conditional same-scale comparison. The low-scale tree ratio $m_H^2/(2v_{\rm EW}^2)$ alone supplies no high-scale matching datum. [Bridge spectrum][bridge] · [Published light-flow benchmark][flow]

This verifies the specified bosonic Higgs matching contribution to Question 1. A microscopic finite boundary, a complete threshold and intermediate-EFT calculation, and a matched electroweak vacuum and pole are still needed. Questions 2–4 still require the interacting chiral measure and a unique three-family index, flavor and baryon-operator dynamics, and the gravitational continuum limit and coefficients from the same action. All four original questions remain open. [Original questions][questions]

## Replay

Use Python 3.12 with NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0. Run the following command from the repository root. It downloads five fixed public sources, verifies their SHA-256 digests before loading them, and writes the certificate on stdout. Use the optional `--pins DIRECTORY` flag to replay from the same five files offline. The complete program uses 180-bit Arb arithmetic for numerical enclosures.

~~~sh
python3 -B experiments/ch39-omega-research/standalone/ch39-locking-hard-doublet-quartic/replay.py
~~~

[action]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#L5102
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[quadratic]: https://github.com/the-omega-institute/trureturing-experiments/blob/42dce4188795cff2f6fdc6fb4a15ff2d05a6844d/experiments/ch39-omega-research/standalone/ch39-locking-bosonic-doublet-threshold/README.md
[vectors]: https://github.com/the-omega-institute/trureturing-experiments/blob/6fcfbb4c4b64a41eb9421ddd207ad6bda2eff96c/experiments/ch39-omega-research/standalone/ch39-locking-vector-doublet-threshold/README.md
[martin]: https://arxiv.org/abs/hep-ph/0111209
[pole]: https://arxiv.org/abs/hep-ph/9907254
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#sec-ou-0-1
