# The fixed cubic bridge and its bare Regge term exclude nonnegative vacuum curvature

Fix the one-loop $SU(5)\times SU(10)$ cubic chord-weight bridge on the nineteen-point Behrend shell and its original bare Regge Einstein coefficient. At $g_i(1\,{\rm TeV})=(0.467453,0.63811,1.0583)$ with unified hypercharge normalization, $g_{10}/g_5=1$, and $M_P=G_{\rm meas}^{-1/2}=1.22089\times10^{19}\,{\rm GeV}$, every individual actual positive zeta ordinate and every common positive cutoff probability law fails to give both measured $G$ and $\Lambda G\ge0$. At ordinals through 7003, measured $G$ forces $\Lambda G<-1.70\times10^{-7}$. Starting at ordinal 7004, the inverse Newton coefficient exceeds the measured normalization by more than $1.28\times10^{-4}$. The evidence is a conditional written proof, exact shell and field counts, an exact polynomial sign check, and directed Arb arithmetic with a certified finite zero count. [Cubic shell][cubic] · [Original bare term][bare] · [Signed heat coefficients and spectrum][signed]

## Spectrum and local gravity assumptions

Use the electroweak-symmetric locking vacuum $X_{\rm bridge}=vP,\ Y_{\rm bridge}=v(I-P)$ with the published sextic potential, equal Yukawa moduli within each heavy family sector, zero extra light–heavy mixing, and the matched fundamental Higgs multiplet. The ratio of heavy Yukawa moduli is $\epsilon=E_{\rm cub}(u)$, the rational cubic response on the first cyclic cutoff of the shell. The edge weights are $(12/d)^3$, where $d$ is squared chord length. The common height sets
$$
u=1-\frac{1}{2(\gamma^2+1/4)},\qquad
M_{\rm bare}
=\frac{v}{g_{\rm low}}\sqrt{\frac{2\pi}{3\sqrt5/2}
  \left(\gamma^2+30+\frac14+\frac{2}{15}\right)},\qquad
b=\frac{M_{\rm bare}^2}{M_P^2}.
$$
This is an ordinate-only phase prescription. On the critical line the $u$ formula equals $\operatorname{Re}[(\rho-1)/\rho]$, and its definition by height covers any higher ordinate without assuming the Riemann hypothesis. A phase prescription that additionally depends on $\operatorname{Re}\rho$ would need a separate analysis. The bare formula adopts lattice spacing $1/v$, tree color stiffness $1/g_{\rm low}^2$, and the same $\gamma$ in the gauge phase and bare face weight. The $\sqrt{H}$ magnetic-shell mass trial studied separately uses a different mass prescription. [Bare identification and matching][details] · [Direct magnetic mass test][magnetic]

Keep the minimally coupled parity-even signed heat-kernel coefficients through first order in the curvature of an external metric. Add $b$ to the induced Einstein coefficient. Set the bare cosmological coefficient and the absolute tree vacuum energy to zero and include the Higgs partner and massless weak doublet exactly as in the pinned census. For $E_j(y)=\int_1^\infty e^{-yt}t^{-j}\,dt$, define
$$
x=Q^2/M_P^2,\quad z_i=m_i^2/M_P^2,\quad
A(x)=x\sum_i\alpha_i E_2(z_i/x),\qquad B(x)=x^2\sum_i g_i E_3(z_i/x).
$$
Here $\alpha_i,g_i$ are signed field weights including multiplicities as in the pinned action. The sums of $g_i$ and positive $g_i$ are $446$ and $656$. The corresponding curvature weights are $\alpha=\sum_i\alpha_i=23/6$, $\alpha_+=404/6$, and $\alpha_-=381/6$, with $\alpha_-$ the magnitude of the negative weights. The massless contributions give $S_R(0^+)=1/3$ and $S_0(0^+)=-61/2$, where $S_R=A/x$ and $S_0=B/x^2$. The replay rebuilds the scalar Hessian counts and verifies $0\le z_i<z_c=2\times10^{-7}$ on the whole cubic response range. The highest scalar has $m^2=48v^2$, with $v<7.63\times10^{14}\,{\rm GeV}$. The 111 massive vectors carry all massive negative $\alpha_i$, with total magnitude $111/2$ and $z_i<z_V=2.5\times10^{-8}$. [Complete field census][signed] · [Common cutoff prescription][mixtures] · [Chapter 11 weights][chapter11]

At a fixed $\gamma$ let $X=Q^2/M_P^2$ have any probability law on $0<X<\infty$, using that law in both moments of the fixed spectrum. The equations at measured $G$ are
$$
 b+\frac{\mathbb E A(X)}{2\pi}=1,\qquad
 \Lambda G=-\frac{\mathbb E B(X)}{4\pi}.
$$
The law may be continuous, atomic, or unbounded in support. In dimensionless proper time $t$ it gives the common multiplier $\Pr(X\ge 1/t)$. The heat sums tend to positive constants as $t\downarrow0$ and are bounded on $t>0$, so averaging the cutoff integrands is justified by Tonelli near zero and absolute integrability away from zero. Since $A(x)/x\to23/6$ and $B(x)/x^2\to223$ at infinity, both negative parts are bounded, and the corresponding finite coefficients require finite first and second moments of $X$. Infinite $\mathbb E X$ gives infinite inverse Newton coefficient. Finite $\mathbb E X$ and infinite $\mathbb E X^2$ give $\mathbb E B=+\infty$. The bounds also hold with an atom at $X=0$ by continuous extension. Each spectrum has a single selected height throughout. [Cutoff mixtures and endpoint control][mixtures]

## The gap in the bare coefficient

The three-coupling matching gives $g_{\rm low}\propto\epsilon^{-134/7}$ and $v\propto g_{\rm low}^{-63/67}$ at fixed inputs. Consequently $v/g_{\rm low}\propto\epsilon^{260/7}$. The replay reconstructs the shell components and uses exact root counts to show that the rational response has a nonvanishing denominator and positive derivative on $0\le u\le1$. A directed evaluation encloses the whole response by $(4.60,4.61)\times10^{-5}$ and certifies the mass bounds uniformly. The two factors in $M_{\rm bare}$ are positive and strictly increasing for the positive heights at issue.

| Ordinal | Height, rounded | $b$, rounded |
| --- | ---: | ---: |
| 7003 | 7267.0225728109232 | 0.99993773764263380 |
| 7004 | 7267.8511619073880 | 1.0001657771888557 |

The total zeta counts $N(7267.02)=7002,\ N(7267.5)=7003,\ N(7267.86)=7004$ certify adjacency, including multiplicities and zeros anywhere in the critical strip. The bounds $6.22\times10^{-5}<1-b_{7003}<6.23\times10^{-5}$ and $1.657\times10^{-4}<b_{7004}-1<1.659\times10^{-4}$ then partition all positive actual heights by monotonicity. [Earlier gap at $1.2209\times10^{19}\,{\rm GeV}$][bare] · [FLINT zero counting and isolation][flint]

## Uniform bounds for every cutoff law

For $y\ge0$, $0\le E_2(y)\le1$ and $0\le 1/2-E_3(y)\le y$ by $1-e^{-yt}\le yt$. Bounding the lost positive vacuum weights and retaining the full massless value as a lower bound on the negative vacuum weights yields
$$
 B(x)\ge\beta x^2-dx,\qquad
 -\alpha_-x\le A(x)\le\alpha_+x,\qquad
 \beta=223,\quad d=656z_c .
$$
Write $m=\mathbb E X$. When $\mathbb E B\le0$, we have $\beta m^2\le\beta\mathbb E X^2\le dm$, so $m\le d/\beta$. Measured $G$ thus requires
$$
 |1-b|\le\frac{\max(\alpha_+,\alpha_-)\,d}{2\pi\beta}
 <6.31\times10^{-6}.
$$
The two adjacent zeros already exclude this interval at every actual height.

For ordinals through 7003, any law giving measured $G$ has $m\ge 2\pi(1-b_{7003})/\alpha_+$. The polynomial $\beta m^2-dm$ is increasing on this range. Its value gives $\Lambda G<-5.3\times10^{-10}$. The vector-specific mass cap tightens the result. Set $D_z(x)=x[1-E_2(z/x)]$. It increases in $z$, and $D_z'(x)=1-e^{-z/x}$ makes it concave in $x$. The massless negative weights have $D_0=0$. The positive-weight deficits can only decrease $A$, so Jensen yields
$$
 \mathbb E A\le \alpha m+(111/2)D_{z_V}(m).
$$
For $m\ge z_V$, splitting the integral at $m/z_V$ and using $1-e^{-s}\le\min(1,s)$ gives $D_{z_V}(m)\le z_V[1+\log(m/z_V)]$. The right side of the Jensen bound is increasing for all $m>0$, and its logarithmic upper estimate at $m=9.85\times10^{-5}$ is strictly below $2\pi(1-b_{7003})$. Thus $m>9.85\times10^{-5}$ and
$$
 \Lambda G\le -\frac{\beta m^2-dm}{4\pi}<-1.70\times10^{-7}.
$$
Keeping $\beta\operatorname{Var}(X)$ in the lower estimate for $\mathbb E B$ gives an additional nonnegative cost for cutoff dispersion. At ordinal 7003 the exact spectrum also admits a single cutoff with measured $G$, at $x=0.00010307032852\ldots$ and $-1.885\times10^{-7}<\Lambda G<-1.884\times10^{-7}$. The witness places the supremum among all central-input heights and laws giving measured $G$ between $-1.885\times10^{-7}$ and $-1.70\times10^{-7}$. This brackets the magnitude of the supremum within a factor $1.11$. The optimizing law and exact supremum remain undetermined.

For ordinals starting at 7004, integrating $1-e^{-yt}\le\sqrt{yt}$ gives $E_2(y)\ge1-2\sqrt y$. Keeping the negative curvature weights at full size gives
$$
 A(x)\ge \alpha x-2\alpha_+\sqrt{z_c x}
 \ge -\frac{\alpha_+^2 z_c}{\alpha}.
$$
Completing the square in $\sqrt{x}$ gives the last inequality, which remains valid after averaging. The resulting inverse Newton coefficient is at least $b_{7004}-\alpha_+^2z_c/(2\pi\alpha)>1+1.28\times10^{-4}$. [Square-completion bound for the pinned spectrum][signed]

## Input sensitivity and a retuned solution

NIST's 2022 CODATA value is $M_P=1.220890(14)\times10^{19}\,{\rm GeV}$. At 7003 the bare scale falls about $3.80\times10^{14}\,{\rm GeV}$ below the central value, about $2.7$ of the quoted standard uncertainties in $M_P$ alone. The $1\,{\rm TeV}$ marginal half-widths in Antusch, Hinze and Saad, Table 2, are $(0.000027,0.00003,0.0030)$ for $g_1,g_2,g_3$. These are scale- and scheme-specific inputs. At fixed height the exact finite-change formula from the same matching is
$$
 \Delta\log M_{\rm bare}=\frac{\pi}{21}(-220\,\Delta I_1+648\,\Delta I_2-428\,\Delta I_3),
 \qquad I_i=4\pi/g_i^2(1\,{\rm TeV}).
$$
With $g_1,g_3,M_P$ held fixed, $g_2$ alone puts $b=1$ at 7003 with $\Delta g_2/g_2=-5.203010939\ldots\times10^{-9}$, an absolute move of about $3.32\times10^{-9}$. This move lies well inside the tabulated $g_2$ marginal half-width. The derivative follows symbolically from the two linear matching formulas for the logarithms of $v$ and $g_{\rm low}$. [CODATA][codata] · [Gauge inputs and uncertainties][gauge] · [Earlier sensitivity calculation][details]

A nearby retuning matches both effective coefficients with a strictly positive single cutoff. Hold ordinal 7003 fixed and vary $g_2$ continuously between the points corresponding to $b=1-10^{-8}$ and $b=1+10^{-8}$. Both endpoint shifts and every intermediate shift have $|\Delta g_2/g_2|<5.3\times10^{-9}$. The replay encloses the re-matched spectrum on that interval and certifies $z_i>10^{-18}$ for every massive mode. For $0<x\le10^{-61}$, $e^{-z_i/x}\le x/(x+z_i)$ bounds the massive terms in each heat sum and in $B'(x)=x\sum_i g_i e^{-z_i/x}$. In particular, $-31<S_0(x)<-30$, $B'(x)<0$, and $1/4<S_R(x)<5/12$. For each $g_2$ in the interval, the unique $x$ inside $(10^{-62},10^{-61})$ with $-B(x)/(4\pi)=10^{-122}$ exists by the endpoint values and varies continuously with $g_2$. Along this curve $|A(x)|/(2\pi)<10^{-8}$, so $b+A(x)/(2\pi)-1$ changes sign across the tuning interval. An intermediate $g_2$ therefore matches measured $G$ and this positive target exactly. It needs $1-b=A(x)/(2\pi)$ of order $10^{-63}$ and $Q$ of order $10^{-12}\,{\rm GeV}$. This establishes sensitivity by an existence argument within the assumed coefficient formulas. Predicting that adjustment and justifying the regulated effective action at that cutoff would require additional physics. The fixed-input exclusion gives no general confidence region over observational errors or higher-loop shifts.

## Relation to the four original questions

1. Gauge and Higgs thresholds enter as the specified one-loop matching. A common-action solution still needs the microscopic heavy spectrum, threshold operators, higher-loop closure, and the light Higgs observables.
2. The heat census takes three light Weyl families as given. A nonperturbative chiral operator and a mechanism selecting three families remain open.
3. Equal heavy Yukawa moduli determine the bridge spectrum used here. Light Yukawa singular values, CKM and PMNS mixing, neutrino masses, and the all-orders proton selection rule remain open.
4. The result excludes simultaneous matching of the local first-curvature Einstein and volume coefficients for this prescription at central inputs. Deriving the Regge identifications, the common regulator, the absolute vacuum normalization, the validity of the curvature expansion, and Lorentzian massless spin-two propagation remains open. A curved saddle requires the field equations and independent control of their curvature corrections. [Original four questions][questions]

## Replay

Use Python with NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0 (FLINT 3.6.0). Run the checker from this directory.

~~~sh
python3 -B replay.py
~~~

The checker reads five public inputs at the fixed commit and checks SHA-256 before execution. To replay offline, supply the four source scripts from the pinned replay directory and the pinned signed-supertrace checker, saved as <code>supertrace.py</code>, with <code>--pins DIRECTORY</code>. It checks the exact field census and shell derivative, encloses the two adjacent ordinates and checks the three total zero counts, bounds the all-height moments, and verifies the central-input atom and retuning brackets.

[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[bare]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/ch39-common-shell-planck-scale.py
[details]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E5%90%8C%E4%B8%80%E9%9B%B6%E7%82%B9%E4%B8%8B%E9%87%8D%E6%96%B0%E8%81%94%E7%AB%8B%E7%90%83%E5%A3%B3%E8%B4%A8%E9%87%8F%E4%B8%8E%E8%A3%B8%E7%89%9B%E9%A1%BF%E6%A0%87%E5%BA%A6
[signed]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[mixtures]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md
[magnetic]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[chapter11]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch11-induced-gravity-and-dark-energy.md#sec-ch11-visible-spectrum-gap
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[flint]: https://flintlib.org/doc/acb_dirichlet/zeta-zeros.html
[codata]: https://physics.nist.gov/cgi-bin/cuu/Value?plkmc2gev
[gauge]: https://arxiv.org/html/2510.01312v2#Sx1.T2
