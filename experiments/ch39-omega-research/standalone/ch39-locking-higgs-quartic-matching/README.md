# Higgs quartic matching on the fixed cubic locking branch

At the six fixed actual zeta zeros $n=11485,\ldots,11490$, the one-loop hard scalar and vector coefficient of $(H^\dagger H)^2$ is $0.12037069439885\ldots$ at the locking scale $v\simeq 7.606\times10^{14}\,\mathrm{GeV}$. Transporting the weak-scale $\overline{\mathrm{MS}}$ input range to that **same scale** with the stipulated light SM flow gives $\lambda(v)\in[-0.033242,-0.028975]$. At the scale where the isolated bosonic mass term vanishes, the quartic excess is still above $0.08233$. The bounds certify a test of the fixed continuum model at the specified loop orders. [Fixed action and quadratic certificate][quadratic] · [Replay](replay.py) · [Certificate](certificate.json)

## Finite scalar and vector threshold

Use the five-term locking potential with coefficients $1,1,1,1,v^{-2}$, the portal $h^\dagger T(X)h/2$, and canonical tree kinetic terms. At $X=vP,Y=vQ$ put $x=H^\dagger H$, $y=x/v^2$, $R=\mu/v$, and use a unit weak direction. The tree potential vanishes along this branch. Its locking gradient also vanishes for each $x$, so there is no classical heavy-field displacement. In the loop expansion a one-loop displacement about that stationary branch affects its potential value at higher order. The canonically normalized scalar matrix in units of $v^2$ is

$$
M_S(y)=
\begin{pmatrix}A+yB & \sqrt y\,C \\ \sqrt y\,C^\mathsf{T} & I_6\oplus0_4\end{pmatrix},
\qquad
A=J^\mathsf{T}J,\quad B=L^\mathsf{T}L/2,\quad C=L^\mathsf{T}R_h/2.
$$

Here $J$ is the realified Jacobian of the five locking residuals, $L(U,Z)=(UK_ke)_k$, $R_h(h)=(PK_kh)_k$, and $K_ku=u\wedge e_k$. This uses the full color-partner mixing. Denote its six nonzero columns by $C$ after dropping the four identically zero weak columns. The positive semidefinite matrix $B-CC^\mathsf{T}$ annihilates $\ker A$, as verified by the integer products in the replay. Taking the Schur complement of $I_6$ proves that the 112 locking zero modes and the four weak zero modes remain zero. Their constant-background scalar determinant is scaleless in dimensional regularization. [Pinned real and imaginary Hessians][quadratic]

Set $F_S(z)=z^2(\log(z/R^2)-3/2)$ and let $\Gamma$ enclose the positive masses while excluding zero and the log cut. The Schur determinant for $zI-M_S(y)$ gives the coefficient of $y^2$ in its log as $-\operatorname{tr}[(R_A E)^2]/2$, where $R_A=(zI-A)^{-1}$ and $E=B+CC^\mathsf{T}/(z-1)$. The scalar quartic is therefore

$$
\Delta\lambda_S(R)=\frac{1}{128\pi^2}
   \frac1{2\pi i}\oint_{\Gamma} F_S'(z)\operatorname{tr}[(R_A E)^2]\,dz .
$$

To evaluate it, reconstruct both integer $200\times200$ blocks of $A$ and check $p(A)=0$ for $p(z)=z(z-2)(z-4)(z-6)(z-10)(z-12)(z-48)(z^2-10z+12)$. Matrix Horner division gives the exact numerator of $R_A$. Compress it to the support of $B$ and $C$ and multiply the polynomials to obtain $\operatorname{tr}[(R_A E)^2]=N(z)/[16D(z)^2]$ for $D=(z-1)p(z)$. The certificate gives the integer coefficients. At a positive root $s$ of $D$, the double- and single-pole coefficients are

$$
d_s=\frac{N(s)}{16D'(s)^2},\qquad
a_s=\frac{N'(s)-N(s)D''(s)/D'(s)}{16D'(s)^2}.
$$

The replay sums $d_s F_S''(s)+a_s F_S'(s)$ with directed Arb bounds. The explicit scale slope is $-20/(32\pi^2)$ from $\operatorname{tr}B^2=20$. At $R=1$ the scalar coefficient is $0.05969869162304246\ldots$.

For vectors, the source-only insertion is $yg^2 D_V$, where $g=g_5=g_{10}$ and $(D_V)_{ab}=e^\dagger\{t_a,t_b\}e$ for generators with $\operatorname{tr}t_at_b=\delta_{ab}/2$. On the unbroken and mixed source sectors its squared traces are $57/50$ and $3/2$. The replay checks the source contractions and the vanishing off-block terms. The unbroken-sector source weights are $(p_H,p_0)=(3/4,1/4)$ at masses squared $(s_H,s_0)=(4g^2,0)$. The mixed-sector weights are $p_\pm=(1\pm1/\sqrt2)/2$ at $s_\pm=(2\pm\sqrt2)g^2$. The 75 pure target directions have zero source insertion. [Vector spectrum and normalization][quadratic]

Write $G(s)=s(\log(s/R^2)-1/3)$, $G(0)=0$, and $D_G(s,t)=(G(s)-G(t))/(s-t)$ with $D_G(s,s)=G'(s)$ for positive $s$. The second variation of the trace of $F_V(s)=s^2(\log(s/R^2)-5/6)$ then yields

$$
\Delta\lambda_V(R)=\frac{3g^4}{64\pi^2}\left[
  \frac{57}{50}\bigl(p_H^2 D_G(s_H,s_H)+2p_Hp_0D_G(s_H,0)\bigr)
  +\frac32\sum_{i,j\in\{+,-\}}p_ip_jD_G(s_i,s_j)\right].
$$

The light vector squared masses start at $xg^2p_0(1/2,1/2,4/5)$, the two $W$ and one $Z$ values with tree-matched $g_{\rm low}=g/2$ and $g_Y^2=3g_{\rm low}^2/5$. Their entire order-$x^2$ Coleman–Weinberg term, including the logarithm in $x$, is common to the low EFT and cancels in Landau-gauge, zero-momentum $\overline{\mathrm{MS}}$ matching. The positive–zero pairs in the displayed formula survive that subtraction. The remaining slope is $-3g^4[(57/50)(1-p_0^2)+3/2]/(32\pi^2)$. At $R=1$ the vector contribution is $0.06067200277581198\ldots$, and the scalar-plus-vector hard slope in $\log R$ is $-0.12087924483904\ldots$. Light fields common to both theories cancel at the same order when their tree couplings match. A one-loop Higgs field normalization multiplies the tree weak coefficients, which vanish in this benchmark. [Effective-potential convention][martin]

The exact quadratic evidence gives $\Delta m^2(v)/v^2=1.358181142354596\ldots$, about $+7.8568\times10^{29}\,\mathrm{GeV}^2$. The slope in $\log R$ is $-[283+3(72/5)g^4]/(16\pi^2)=-2.43738985009808\ldots$. The factor of three in the vector term follows from the transverse determinant, and the replay checks this slope against the pinned quadratic certificate. It gives the unique zero at $R=1.74582583379886\ldots$. Evaluating the quartic with its hard slope there gives $0.0530134307112\ldots$. [Quadratic evidence][quadratic]

## Light SM input and scale transport

Define $V(H)\supset\lambda(H^\dagger H)^2$. The $173.34\,\mathrm{GeV}$ interval $[0.125,0.128]$ comes from the earlier critical-quartic analysis. It includes the Buttazzo et al. NNLO pole-to-$\overline{\mathrm{MS}}$ central readout $0.12604$ at their reference pole masses. The tree conversion $m_H^2/(2v_{\rm EW}^2)\simeq0.1294$ uses $m_H=125.25\,\mathrm{GeV}$ and $v_{\rm EW}=246.22\,\mathrm{GeV}$. It is a separate tree-level quantity. Use $t=\log(\mu/1\,\mathrm{TeV})$ and the fixed 1 TeV gauge and Yukawa data

$$
(g_1,g_2,g_3)=(0.467453,0.63811,1.0583),\qquad
(y_t,y_b,y_\tau)=(0.8616,0.01401,0.010101),
\qquad g_1^2=5g_Y^2/3 .
$$

These are the inputs of the coupled light flow. Its Yukawa reference table supplies the Yukawas. The Higgs boundary comes from the weak-scale interval. Evolve the gauge and Yukawa data backwards to $173.34\,\mathrm{GeV}$ using the same equations to set the background for the forward transport of $\lambda$. The result at 1 TeV is $[0.0944013206441,0.0977855232365]$, within the earlier interval $[0.093126798543,0.099073148592]$ obtained with a top-input band and top-only flow. The NNLO reference point $0.12604$ alone maps to $0.0955738583070\ldots$ at 1 TeV in this truncation. [Weak-scale range and earlier bounds][portal] · [Buttazzo et al., Eq. 55][weak] · [Yukawa reference, Table 2][inputs] · [Pinned coupled equations and input conventions][flow]

The background has two-loop SM gauge running, one-loop third-family Yukawas, and vanishing other Yukawas and flavor mixing. The replay implements the coupled equations in ordinary hypercharge, using $(g_Y^{-2},g_2^{-2},g_3^{-2},y_t^2,y_b^2,y_\tau^2)$. In particular $16\pi^2\,d\log y_\tau/dt=3y_t^2+3y_b^2+(5/2)y_\tau^2-(15/4)g_Y^2-(9/4)g_2^2$ as in the pinned coupled flow. The Higgs quartic evolves at one loop with $T_f=3y_t^2+3y_b^2+y_\tau^2$,

$$
16\pi^2\dot\lambda
=24\lambda^2+(4T_f-9g_2^2-3g_Y^2)\lambda
+\frac38\left[2g_2^4+(g_2^2+g_Y^2)^2\right]-6y_t^4-6y_b^4-2y_\tau^4 .
$$

Because the background is independent of $\lambda$ at these orders, uniqueness for the scalar equation orders every interior trajectory between the endpoint trajectories. For each signed log-time step $d$, the replay pads the state box by $p=0.04$ in every coordinate. It checks that the inverse gauge variables stay positive and that $|d F_i|<p$ throughout the padded box, for vector field $F$. This first-exit bound gives a tube obtained by integrating the enclosed derivative over the step. Formal series substitution gives the time derivatives at the starting box up to degree five and bounds the sixth derivative over the tube. The Taylor remainder and the tube verify the endpoint and continuous-window enclosures respectively. These enclosures control rounding and integration error in the stated equations. Higher orders and the physical input uncertainty outside the specified intervals are separate. [One-loop quartic in the SMDR convention][betas] · [Independent interval replay](replay.py)

## Same-scale residual and renormalized boundary

Write the leading matching relation as $\lambda_{\rm low}(\mu)=\lambda_{\rm high}(\mu)+\Delta\lambda_{\rm hard}(\mu)$ with the high quartic counted as a loop-order local coefficient and all displayed locking inputs frozen. The residual is $\Delta\lambda_{\rm hard}-\lambda_{\rm low}$, so the required leading high-side coefficient is its negative. The following intervals are rounded outwards. The full window covers $v\in[7.59,7.63]\times10^{14}\,\mathrm{GeV}$ and $g\in[1.236,1.242]$ independently, containing the original full cubic phase family. The six-zero column uses the tighter enclosure of its fixed scale and coupling. [Cubic response and bounds][shell]

| Quantity | Six fixed zeros | Full pinned window |
| --- | ---: | ---: |
| Hard quartic at $\mu=v$ | $0.12037069439885\ldots$ | $[0.1194118,0.1211955]$ |
| Pure SM $\lambda(v)$ | $[-0.033242,-0.028975]$ | $[-0.033244,-0.028973]$ |
| Hard excess at $v$ | $[0.149346,0.153612]$ | $[0.148385,0.154440]$ |
| Required $\lambda_{\rm high}(v)$ at leading order | $[-0.153612,-0.149346]$ | $[-0.154440,-0.148385]$ |
| Isolated bosonic mass zero scale $\mu_m/v$ | $1.74582583379886\ldots$ | $[1.739016,1.752382]$ |
| Hard quartic at $\mu_m$ | $0.0530134307112\ldots$ | $[0.0512998,0.0546704]$ |
| Pure SM $\lambda(\mu_m)$ | $[-0.033552,-0.029316]$ | $[-0.033558,-0.029311]$ |
| Hard excess at $\mu_m$ | $[0.082330,0.086566]$ | $[0.080611,0.088228]$ |
| Required $\lambda_{\rm high}(\mu_m)$ at leading order | $[-0.086566,-0.082330]$ | $[-0.088228,-0.080611]$ |

Differentiating the affine hard mass coefficient in $\log R$ shows that it can reach a weak-scale magnitude only in a narrow neighborhood of $\mu_m$. The full-window bound on the quartic excess also covers $|\Delta m^2|\le10^6\,\mathrm{GeV}^2$, by enlarging $\log R$ at both ends by $10^6/(v^2|\partial_{\log R}(\Delta m^2/v^2)|)$. Thus choosing a single subtraction scale at which both renormalized weak tree coefficients are prescribed zero fails even with this generous mass tolerance. Prescribing both coefficients to vanish at a new scale selects a new boundary. Changing the scale for one fixed renormalized theory requires evolving its coefficients and compensating the displayed explicit logs. The nonzero quartic logarithm comes from a local UV divergence and requires the quartic counterterm even under the zero renormalized boundary condition. The required high coefficient in the table is a leading additive diagnostic. Treating it as an order-zero tree coupling would change the scalar Hessian and require new finite matching and field normalization. [Renormalization and quadratic response][quadratic]

## Intermediate thresholds and the four questions

The actual branch has 21 lighter Dirac components near $M_Y=4.6881561\times10^{10}\,\mathrm{GeV}$, plus nine color–color Dirac components of mass about $1.34v$. At $M_Y$ the light bridge comprises three $(3,2)_{1/6}$ and three $(1,1)_1$ Dirac multiplets. Their given masses depend on $X,Y$, so their direct one-loop $H$ determinant on the fixed tree trough is constant. They nevertheless shift the gauge coefficients by $\Delta b=(14/5,6,4)$ in GUT normalization. With pinned masses, $\Delta(\alpha_i^{-1})=-\Delta b_i\log(v/M_Y)/(2\pi)$ at leading gauge order, about $(-4.320,-9.257,-6.172)$ at $v$. A diagnostic that turns on just these one-loop gauge terms above $M_Y$, keeping the two-loop SM terms, one-loop Yukawa and quartic terms, and continuous couplings there, gives $\lambda(v)\in[-0.029867,-0.025692]$ and $\lambda(\mu_m)\in[-0.029756,-0.025622]$ at the representative fixed-zero scales. Both comparisons retain the opposite signs of the hard quartic and the transported target. This diagnostic uses the same low inputs and fixed high parameters. [Bridge charges][bridge] · [Mass census][census] · [Gauge-only check](certificate.json)

A common matching computation with separated thresholds needs the SM below $M_Y$, the bridge EFT above it and across the subsequent masses, and consistent decoupling and running of all their couplings. The pure SM comparison extrapolates the correctly specified light EFT past $M_Y$ for reference. The gauge-only diagnostic includes the leading indirect bridge effect. A complete two-loop gauge treatment needs the extra matter's two-loop terms and consistent finite gauge matching. Complete Higgs matching needs the allowed Higgs and heavy–light interactions, including any direct Higgs Yukawas, portals and the singlet-phase sector if lifted, along with their boundary conditions and running. The earlier gauge calibration used measured low-side couplings, and the two-loop light gauge trial retains a residual for the separate magnetic-shell mass prescription. Neither the arithmetic input nor the locked action as specified fixes all these coefficients. [Coupled gauge comparison][flow] · [Fixed matching assumptions][quadratic]

Question 1 remains open. This conditional result constrains the quartic boundary and the hierarchy on the fixed branch. The full gauge and Higgs matching, mass boundary at electroweak precision, and relation to an actual Higgs pole remain to be derived. A pole calculation requires a matched broken stationary point, tadpoles, field normalization, and momentum-dependent self-energies with a consistent infrared treatment. Question 2 still requires the interacting chiral measure and unique three-family index. Question 3 still requires flavor, neutrino and baryon-operator dynamics. Question 4 still requires the spin-two continuum limit and both gravitational normalizations from the same action. [Original four questions][questions] · [Pole and gauge dependence][pole]

## Replay

Run the following in this directory with Python 3.12.13, NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0. The script verifies SHA-256 digests for the four fixed public arithmetic sources and the quadratic certificate. For offline use point `--pins` at the five files named in the source manifest. The output records directed enclosures and the exact scalar resolvent numerator and denominator.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay.py > replayed.json
cmp certificate.json replayed.json
~~~

[quadratic]: https://github.com/the-omega-institute/trureturing-experiments/blob/42dce4188795cff2f6fdc6fb4a15ff2d05a6844d/experiments/ch39-omega-research/standalone/ch39-locking-bosonic-doublet-threshold/README.md
[flow]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[portal]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-critical-quartic-requires-a-bare-portal.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[census]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[betas]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-smdr/betas.c#L105-L168
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[weak]: https://arxiv.org/html/1307.3536#S3.E55
[martin]: https://arxiv.org/abs/hep-ph/0111209
[pole]: https://arxiv.org/abs/hep-ph/9907254
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
