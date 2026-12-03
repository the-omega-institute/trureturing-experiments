# The fixed prime-19 window excludes measured Newton gravity with nonnegative vacuum curvature

At the pinned central couplings the bare inverse Newton coefficient averaged over the fixed positive-ordinate window is about $0.0202$, both with weights $W$ and with weights $WP_{19}$. The measured value is $1$ in the same units. For either ordinate law, nonnegative local vacuum curvature limits the absolute induced correction to $4.4\times10^{-7}$. This holds for every positive probability law on the common proper-time cutoff conditional on the ordinate and for arbitrary nonnegative fermion masses in the fixed census. The evidence consists of a conditional written proof, directed finite arithmetic, and rational bounds for the positive-ordinate tail. [Pinned Regge prescription][regge] · [Pinned prime-19 return][return] · [Pinned matter census][census]

## Positive-ordinate law and bare Einstein coefficient

Let $\gamma>0$ run over ordinates of nontrivial zeta zeros with analytic multiplicity, including distinct zeros at a common ordinate. All functions below are evaluated at the real ordinate. Write
$$
 W(t)=\operatorname{sinc}^4((t-1024)/128)+\operatorname{sinc}^4((t+1024)/128),qquad
 P_{19}(t)=\frac{145+17\cos(t\log 19)}{162},
 \qquad \operatorname{sinc}(u)=\sin(u)/u,quad \operatorname{sinc}(0)=1.
$$
The return $P_{19}$ is for site $(13,13,23)$ on the pole-grounded nineteen-point Behrend shell. It lies in $[64/81,1]$. The two sinc terms cannot vanish together since their arguments differ by $16$, which is no integer multiple of $\pi$. Given $h=W$ or $h=WP_{19}$, the normalized mass per zero is $h(\gamma)/Z_h(T)$, with $Z_h(T)=\sum_{0<\gamma\le T}h(\gamma)$. The bare mean is $\overline b_h(T)=Z_h(T)^{-1}\sum_{0<\gamma\le T}h(\gamma)b(\gamma)$. Use the same definition with $T=\infty$ for the all-positive ensemble. The earlier return calculation doubled both sums to include negative ordinates. That factor cancels. Height zero carries no mass, and no critical-line assumption is needed for the tail on real ordinates. [Window, return, and paired convention][return]

Use the cubic chord weights $(12/d)^3$ for squared chord distance $d$ and the pinned response $\epsilon=E_{\rm cub}(u)$, with $u=1-[2(\gamma^2+1/4)]^{-1}$. Keep the source one-loop matching at $g_i(1\,{\rm TeV})=(0.467453,0.63811,1.0583)$, with unified hypercharge normalization, $g_{10}/g_5=1$, and $M_P=G_{\rm meas}^{-1/2}=1.22089\times10^{19}\,{\rm GeV}$. The original bare term is
$$
 b(\gamma)=\frac{2\pi}{3\sqrt5/2}
     \left(\frac{v(\gamma)}{M_Pg_{\rm low}(\gamma)}\right)^2
     \left(\gamma^2+\frac{1823}{60}\right).
$$
The replay evaluates the ratio $v/g_{\rm low}$ through $\epsilon(u)$ and the matching equations on each archived box. It also certifies the interval for the whole response on $0\le u\le1$ by the pinned exact polynomial check. Applying the matching equations on that interval gives $0.618<g_{\rm low}<0.621$, $0<v<7.63\times10^{14}\,{\rm GeV}$, and $g_5=g_{10}=2g_{\rm low}<1.242$. In particular $0<b(\gamma)<C(\gamma^2+1823/60)$ with the rational constant $C=1/50{,}000{,}000$. This last bound is used for the omitted tail. [Cubic response, matching, and bare term][regge]

## Finite and all-positive means

| Cutoff used | Positive zeros | Weight | Finite mean of $b$ | All-positive mean bound |
| ---: | ---: | --- | --- | --- |
| 2048 | 1,561 | $W$ | $[0.020160927623441, 0.020160927623442]$ | $[0.020143084802871, 0.020401406488811]$ |
| 2048 | 1,561 | $WP_{19}$ | $[0.020162297868591, 0.020162297868592]$ | $[0.020142048952514, 0.020435219224607]$ |
| 8192 | 8,049 | $W$ | $[0.020176967248553, 0.020176967248554]$ | $[0.020176914415633, 0.020188363869658]$ |
| 8192 | 8,049 | $WP_{19}$ | $[0.020178394862481, 0.020178394862482]$ | $[0.020178334897797, 0.020191328970285]$ |

The pinned table contains 8,049 actual-zero intervals with endpoints $[k,k+1]2^{-48}$, paired with unused smooth-height intervals. The checker isolates the first 8,050 actual zeros afresh with FLINT, verifies the archived enclosures and ordered cutoff endpoints, and obtains the full zero counts at both cutoffs. The distinct intervals and total counts certify that the sums include every zero through the cuts with its multiplicity. Recomputing the sums on the fresh boxes gives enclosures contained in those from the archived boxes. The $W$ normalization and the $W$-mean of $P_{19}$ also agree with the published return certificate at both cuts. [Archived heights][heights] · [Archive verification][height-origin] · [Original certificate][return-certificate] · [Joint certificate](certificate.json)

For the infinite sums, write $N(t)=t\log(t/(2\pi e))/(2\pi)+R(t)$, counting positive ordinates with multiplicity. For $t\ge e$, use the source consequence $|R(t)|\le (2/5)\log t+10$ of the explicit zero-count estimate. For $p=2,4$, Stieltjes integration by parts gives
$$
 \sum_{\gamma>T}\gamma^{-p}=-N(T)T^{-p}+p\int_T^\infty N(t)t^{-p-1}\,dt.
$$
The main term equals $T^{1-p}[\log(T/(2\pi))+1/(p-1)]/[2\pi(p-1)]$. The error in absolute value is at most $T^{-p}[2((2/5)\log T+10)+2/(5p)]$. At $T=2^k\ge2048$, use $\ell=7k/10$, $2\pi>6$, and $\log 6>7/4$. The resulting rational upper bound is
$$
 J_p(T)=\frac{\ell-7/4+1/(p-1)}{6(p-1)T^{p-1}}+
          \frac{2((2/5)\ell+10)+2/(5p)}{T^p}.
$$
For $t>T$ one has $h(t)\le W(t)\le L_Tt^{-4}$ for $L_T=128^4[1+(T/(T-1024))^4]$. For either weight the omitted denominator lies in $[0,L_TJ_4(T)]$, and the omitted numerator lies in $[0,CL_T(J_2(T)+(1823/60)J_4(T))]$. These finite rationals give absolute convergence. If $n,d$ are the finite numerator and denominator and $n_*,d_*$ their respective tail upper bounds, the infinite mean lies in $[n/(d+d_*),(n+n_*)/d]$. Both cutoffs independently give the infinite exclusion. [Zero count, Corollary 1.2][zero-count] · [Earlier window bound][return]

## Any common cutoff with nonnegative vacuum

Use the pinned parity-even one-loop local proper-time determinant through first order in the curvature, with zero bare volume and zero absolute tree vacuum energy. The locking scalars and vector masses and the matched Higgs multiplet follow the sources. Keep the signed determinant census while allowing any nonnegative fermion masses. In the following table $g$ is the volume weight and $\alpha$ the Einstein weight per field component. They include the source's ghost and Goldstone conventions. [Signed heat coefficients][heat] · [Field and scalar Hessian census][census]

| Field | Count | $g$ | $6\alpha$ |
| --- | ---: | ---: | ---: |
| Real scalar | 299 | $1$ | $1$ |
| Unbroken gauge generator | 12 | $2$ | $-4$ |
| Massive vector | 111 | $3$ | $-3$ |
| Weyl component | 45 | $-2$ | $1$ |
| Dirac component | 30 | $-4$ | $2$ |

Put $x=Q^2/M_P^2$, $z_i=m_i^2/M_P^2$, and $E_j(y)=\int_1^\infty e^{-ys}s^{-j}\,ds$. Sum over components with their multiplicities. The two coefficients at each $(\gamma,x)$ are
$$
 B=x^2\sum_i g_iE_3(z_i/x),qquad
 A=x\sum_i\alpha_iE_2(z_i/x),qquad K_{\rm ind}=A/(2\pi).
$$
At $x=0$ the coefficients extend continuously by zero. Take any joint probability law for $(\gamma,X)$, with the fixed ordinate marginal and the same draw $X$ in both coefficients. The masses may depend on the ordinate. Averaging the coefficients gives $K=\mathbb E b+\mathbb E K_{\rm ind}$, $G_{\rm eff}=1/(M_P^2K)$, and $\Lambda G_{\rm eff}=-\mathbb E B/(4\pi K^2)$ for finite $K>0$. Thus measured $G$ requires $K=1$, and nonnegative local vacuum curvature requires $\mathbb E B\le0$. [Local action and sign convention][heat] · [Common-cutoff averaging][mixtures]

The positive volume weight is $299+2(12)+3(111)=656$ and the negative weight magnitude is $2(45)+4(30)=210$. The positive and negative Einstein weight magnitudes are $404/6$ and $381/6$. Since $0\le E_2(y)\le1$ and $0\le1/2-E_3(y)\le y$ for $y\ge0$, writing $D(\gamma)=\sum_{g_i>0}g_i z_i$ gives
$$
 B(\gamma,x)\ge223x^2-D(\gamma)x,qquad
 -\frac{381}{6}x\le A(\gamma,x)\le\frac{404}{6}x.
$$
The $E_3$ bound follows by integrating $1-e^{-ys}\le ys$. For the negative weights, $E_3\le1/2$ gives the lower bound even when every fermion is massless.

The scalar trace in units of $v^2$ is $66(2)+49(4)+24(10)+96(6)+14(10)+14(12)+48+6=1506$. The $24$ pairs $5\pm\sqrt{13}$ contribute $24(10)$, and the last $6$ is the Higgs color partner. The unbroken gauge fields are massless. For the massive vectors put $s=3g_5^2+g_{10}^2$ and $r=\sqrt{(3g_5^2-g_{10}^2)^2+4g_5^2g_{10}^2}$. In units of $v^2$, the masses squared are $s,(s-r)/2,(s+r)/2,g_{10}^2$ with multiplicities $12,12,12,75$. Their trace is $24s+75g_{10}^2=72g_5^2+99g_{10}^2$. Weighting the vector trace by $3$ therefore gives
$$
 D(\gamma)=[1506+3(72g_5^2+99g_{10}^2)](v/M_P)^2
 <D_*=[1506+3(72+99)(1.242)^2](7.63\times10^{14}/M_P)^2
 <8.973\times10^{-6}.
$$
[Scalar trace and Goldstone subtraction][census] · [Vector eigenvalues and weights][heat]

The lower bound on $B$ has bounded negative part, and implies a finite second moment whenever $\mathbb E B\le0$, since $223X^2-D_*X\ge(223/2)X^2-D_*^2/(446)$. Now set $m=\mathbb E X$. The same pointwise inequality gives $223m^2\le223\mathbb E X^2\le D_*m$, so $m\le D_*/223$, including $m=0$. This step retains arbitrary correlations. It bounds the induced coefficient by
$$
 |\mathbb E K_{\rm ind}|\le\frac{404/6}{2\pi}\frac{D_*}{223}
 <4.4\times10^{-7}.
$$
Measured $G$ with nonnegative vacuum would therefore require $|1-\overline b_h|<4.4\times10^{-7}$. The certified means exclude this for both finite cutoffs and both all-positive laws. With nonnegative vacuum the 8192 tail bounds give $K<0.020192$ in both all-positive laws.

## Two selected heights and the four questions

Bare values straddle $1$ at ordinals $7003,7004$, with $b_{7003}\simeq0.9999377376$ and $b_{7004}\simeq1.0001657772$. Giving these two points all the mass and choosing $(1-b_{7003})/(b_{7004}-b_{7003})\simeq0.2730331576$ as the mass of ordinal $7004$ forces the bare mean to $1$. That interpolation chooses the ordinate marginal from the Newton target. The prescribed $W$ and $WP_{19}$ laws give positive mass to every included zero and determine the ratios of those masses before applying the Newton or vacuum equations. Correlating a cutoff with these heights changes only the induced terms. [Adjacent zero calculation][regge] · [Joint certificate](certificate.json)

1. The gauge and Higgs scales in this calculation enter through the fixed one-loop matching and scalar spectrum. A microscopic derivation of the thresholds, higher-loop closure and light Higgs observables remains open.
2. The chiral census takes three light Weyl families as input. The interacting four-dimensional measure and a unique three-family selection remain open.
3. The bound permits arbitrary fermion masses within the census. Yukawa spectra, mixing, neutrino masses and the all-orders proton selection rule remain open.
4. The fixed prime window excludes the joint local Einstein and vacuum calibration within the pinned action and normalization. The microscopic sampling law, absolute vacuum and Einstein normalization, validity at a curved saddle, and a Lorentzian massless spin-two limit still require derivations. [Original four questions][questions]

## Replay

Use Python 3.12.13 with python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.5.4 and SymPy 1.14.0. From this directory run

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

The checker fetches the four public sources above by immutable commit and checks each SHA-256 before use. The pinned Regge replay checks the hashes of the nested matching, shell and heat sources. Standard output is the certificate. Decimal intervals in the JSON are closed endpoints in units of $10^{-15}$, including the range for $v/g_{\rm low}$ in GeV. Tail bounds are serialized as exact rational numbers. [Executable replay](replay.py) · [Expected output](certificate.json)

[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[return]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[return-certificate]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/certificate.json
[heights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be
[height-origin]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/verify_heights.py
[census]: https://github.com/the-omega-institute/trureturing-experiments/blob/5e4ed143878eca989ef57b31f850d7e9e16f9584/experiments/ch39-omega-research/standalone/ch39-common-charged-resolution/README.md
[heat]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[mixtures]: https://github.com/the-omega-institute/trureturing-experiments/blob/463fbc72bd77337bfe6e10a98a7b35d2c4b36620/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/cutoff-mixtures.md
[zero-count]: https://arxiv.org/abs/2107.06506v1
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
