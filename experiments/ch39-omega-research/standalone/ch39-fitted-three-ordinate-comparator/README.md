# A fitted three-ordinate comparator for gauge and local gravity matching

On the fixed 49-point monic cubic selector for the nineteen-point Behrend shell, put positive probability on the actual positive zeta zeros numbered $1063,46302,22999$. Give charge sectors $X,E,C$, of charges $(-4,6,1)$, the physical mass units $(S_X,S_Y,S_Y)$ at all three heights. A fitted choice gives exactly $\mathbb E b=1$ for the bare inverse Newton coefficient and $\mathbb E H=(0,0,0)$ for the three gauge residuals. All 27 heavy masses satisfy their respective strict windows. The probability and sector units are selected using the matching targets. The evidence consists of a conditional written proof and a directed interval certificate. [Certificate](certificate.json) · [Pinned gauge model][absolute] · [Pinned Regge normalization][signed]

| Positive zero ordinal | Height (approximate) | Fitted probability (approximate) | Bare $b$ (approximate) |
| ---: | ---: | ---: | ---: |
| 1063 | 1492.180090544 | 0.953499928877 | 0.042160727780 |
| 46302 | 37773.616436853 | 0.031010430745 | 27.016981915252 |
| 22999 | 20394.556303357 | 0.015489640378 | 7.875683325752 |

The fitted units are $S_X\simeq 1.006557297542\times10^{14}\,\mathrm{GeV}$ and $S_Y\simeq 3.034267869733\times10^{11}\,\mathrm{GeV}$. Their ratio is about $331.73$. The absolute-mass windows are $1000\,\mathrm{GeV}<m<\sqrt{4\pi}v(\gamma)$. The smallest of the 27 masses is enclosed by $[322982422,323029522]\,\mathrm{GeV}$. The shared $E,C$ unit and separate $X$ unit meet the earlier necessary sector-normalization bound. A positive charge power law with equal values at $|q|=1$ and $6$ is constant, whereas this fitted unit is larger at $|q|=4$. The earlier exclusions for a common unit and positive charge power-law mixtures still apply to their stated classes. [Certificate](certificate.json) · [Common-unit bound][normalization] · [Charge-law bound][charge-laws]

For a prescribed positive local vacuum coefficient $\Lambda G_{\rm eff}=10^{-122}$, two calibrated common cutoffs also match the measured Newton constant and all three mean gauge residuals. The cutoff brackets are near $3.093\times10^{-12}$ GeV and $1.260\times10^{15}$ GeV. [Vacuum-scale fit and interval proof](vacuum-roots.md)

## Spectra and one-loop projection

At each height use the two angles $\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$, with $\theta_d=\arccos(1-d/1734)$. In each sector let $A,B$ be the positive rotation-character compressions at opposite clocks. Write $D=P(A)-P(B)$ for the pinned real monic cubic $P$. The antiunitary coordinate reflection followed by conjugation exchanges $A$ and $B$ within the character, so $D$ has opposite eigenvalue pairs. With the pivot $e$, $d=(A-B)e$, and $K_A=[e,d,Ae,Ad,A^2e,A^2d]$, the rank-two factorization gives $\det D=-|\det K_A|^2$. Thus when $|\det K_A|>0$, there are exactly three positive eigenvalues and their product is $|\det K_A|$. The replay verifies nonvanishing in each sector and atom. At lower and upper endpoints for the middle eigenvalue it counts respectively two and one positive pivots of $D-\lambda I$ by Hermitian Schur congruence. At the largest eigenvalue's endpoints the counts are one and zero. Division of the product by these two enclosed eigenvalues gives a strictly positive enclosure of the third. The checker multiplies all three by the specified sector unit. [Rank-two factorization][normalization] · [Shell comparison and selector][absolute] · [Replay](replay.py)

Use $\ell_j=\log|\det K_{A,j}|/3$, so the log ratio of the physical geometric means $m_C/m_E$ is $\ell_C-\ell_E$. In gauge order $U(1),SU(2),SU(3)$, define $H$ as the high-side coupling inverse plus the heavy one-loop thresholds minus the coupled light inverse, in $2\pi\alpha^{-1}$ units. For each atom the replay encloses $\epsilon=E_3(1-2/(4\gamma^2+1))$ at the actual height, uses the ensuing one-loop reference $v$ and $g_{\rm low}$, and encloses the coupled light displacement $\delta=Y_{\rm coupled}(v)-Y_{\rm one\,loop}(v)$ at that atom's $v$. The bare term at the same height is
$$
 b=\frac{4\pi}{3\sqrt{5}}\left(\frac{v}{M_Pg_{\rm low}}\right)^2
       \left(\gamma^2+\frac{1823}{60}\right),\qquad M_P=1.22089\times10^{19}\,\mathrm{GeV}.
$$
The $E_3$ here is the pinned cubic chord response. Put $W=(5,3,-8)$ and $\sigma=W\cdot\delta/12$. At the one-loop reference the high-side minus one-loop light difference has zero $W$-projection. The Dirac threshold vector is $4\sum_j I_j\log(v/m_j)$, where $I_X=(4/5,0,1/2)$, $I_E=(3/5,0,0)$, and $I_C=(1/10,3/2,1)$. Taking its projection and then subtracting $W\cdot\delta$ gives $W\cdot H=12(\ell_C-\ell_E-\sigma)$. [Reference and thresholds][absolute] · [Bare coefficient and central inputs][signed]

## Exact weights and scale equations

Let $d_i=\ell_{C,i}-\ell_{E,i}-\sigma_i$ and let $M$ have rows $(1,1,1)$, $(b_i)_i$, and $(d_i)_i$, in the fixed order of the table. Define
$$
 p(\beta)=M^{-1}(1,\beta,0)^{\mathsf T}.
$$
The interval determinant is strictly positive, about $39.57277$, and each component of $p(1)$ is strictly positive. The exact definition gives total weight one, $\mathbb E b=\beta$, and $\mathbb E[W\cdot H]=0$.

Let $H^0$ use both units set to $1\,\mathrm{GeV}$, and $h=\sum_i p_i(\beta)H^0_i$. Define $a=\log(S_X/\mathrm{GeV})$ and $y=\log(S_Y/\mathrm{GeV})$. The mean residual is
$$
 h-a(16/5,0,2)-y(14/5,6,4).
$$
Both scale directions have zero $W$-projection. Setting $y=h_2/6$ and $a=(5h_1-14y)/16$ cancels the first and second components. Since $W_3=-8$, the third component vanishes identically. Exactness follows from these linear identities. The numerical residual enclosures check the implementation. For the given ordinal list, bare target and shared $E,C$ unit, the weights and both scales are unique.

## Positive cutoff and a nearby exact total Newton fit

Use the pinned parity-even local proper-time prescription, the massless light census at the symmetric locking vacuum, zero bare volume, and zero absolute tree vacuum energy. The only varied masses in the heat census are the nine Dirac masses, with representation multiplicities $6,1,3$ per mass in sectors $X,E,C$. Use a common cutoff $Q=5\times10^7\,\mathrm{GeV}$ at all atoms, $x=Q^2/M_P^2$, and $z_i=m_i^2/M_P^2$. Write the heat functions as $\mathcal E_j(u)=\int_1^\infty e^{-ut}t^{-j}\,\mathrm dt$. With the signed weights $(g_i,\alpha_i)$ from the pinned census, put
$$
 S_R=\sum_i\alpha_i\mathcal E_2(z_i/x),\qquad
 S_0=\sum_i g_i\mathcal E_3(z_i/x),\qquad
 K_{\rm ind}=xS_R/(2\pi).
$$
The resulting normalization and curvature product are $K=\beta+\mathbb E K_{\rm ind}$ and $\Lambda G_{\rm eff}=-x^2\mathbb E S_0/(4\pi K^2)$. [Local prescription and census][window] · [Massless and massive bosonic spectrum][heat]

The massless $5$ real scalars, $12$ gauge generators and $45$ Weyl components contribute $1/3$ to $S_R$ and $-61/2$ to $S_0$. For every $\beta\in[1-x,1]$, the weight and log-unit formulas are affine in $\beta$. The replay encloses the whole segment, certifies positive weights, and verifies that all massive fields have $m>6Q$, retaining the strict Dirac mass windows. The positive scalar masses are at least $v$. With $g_5=g_{10}=2g_{\rm low}$, the lightest massive vector has $m^2=(2-\sqrt{2})(2g_{\rm low})^2v^2$. For the massive terms, $\mathcal E_2(z_i/x)<e^{-36}$ and $\mathcal E_3(z_i/x)<e^{-36}/2$. Bounding the sums of absolute weights by $785/6$ and $866$, respectively, gives $1/4<S_R<1/2$ and $-31<S_0<-30$ on the entire segment. Consequently the bare fit at $\beta=1$ has $K>1$ and positive local vacuum curvature. [Certificate](certificate.json)

At $\beta=1-x$ the same estimates give $K<1$. Continuity of the masses, weights and heat integrals gives a total Newton fit with $K=1$ in the interior. The fit is unique on this segment. Indeed, only the 30 Dirac components change mass with $\beta$. If $u=m^2/Q^2>36$ and $s$ is the log unit for that component, then
$$
 \left|\frac{d}{d\beta}\mathcal E_2(u)\right|
 =2|s'|u\mathcal E_1(u)\le 2|s'|e^{-u}.
$$
The inequality follows by bounding $t^{-1}$ by $1$ in the integral for $\mathcal E_1$. With $p'=M^{-1}(0,1,0)^{\mathsf T}$, the derivative of the induced mean has absolute value bounded by
$$
 \frac{x}{2\pi}\left(\frac{\|p'\|_1}{2}
       +20(|a'|+|y'|)e^{-36}\right)<1 .
$$
Thus $K$ is strictly increasing on the segment. The root specifies the weights and units through the same explicit formulas, preserves the three exact gauge equalities, and uses $\beta-1\simeq-8.8978650\times10^{-25}$. At this root the local curvature product is enclosed by $6.82753360576259\times10^{-46}<\Lambda G_{\rm eff}<6.82753360576265\times10^{-46}$. The cutoff, the mass normalizations and the probability law are fitted or chosen inputs. The vacuum calculation fixes a sign in this local prescription and gives the value at the chosen cutoff. [Certificate](certificate.json)

## Scope for Chapter 39

- **Q1.** Averages of all three gauge inverse-coupling residuals vanish in the pinned one-loop heavy matching and coupled light running. Microscopically selected heavy units, full higher-loop threshold closure and the light Higgs observables remain open.
- **Q2.** The construction uses the pinned three-family census. The interacting chiral measure and the mechanism selecting the light families remain open.
- **Q3.** Light Yukawa and neutrino observables and a proton decay coefficient or exact selection rule remain open.
- **Q4.** The local fit permits the measured Newton normalization and positive vacuum curvature with chosen inputs. The dynamical sampling law, absolute vacuum normalization from the microscopic action, curved saddle and Lorentzian helicity-two limit remain open.

The original four questions remain open as a joint derivation from one microscopic action. [Original questions][questions]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The checker fetches public inputs by immutable commit and verifies their SHA-256 digests. It isolates the three ordinates independently with FLINT, checks both full-strip counts at outer dyadic separators, regenerates the selector and the gamma-specific matching inputs, and certifies the weights, scales, masses and heat estimates. Each outer separator is the corresponding height endpoint moved out by $1/8$. Counts $n-1,n$ and the critical-line enclosure inside them imply that the corresponding zero has ordinal $n$ counting multiplicity. The offline option is `--pins DIRECTORY`, with files under their commit IDs and paths relative to `experiments/ch39-omega-research`.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[absolute]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[signed]: https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates
[normalization]: https://github.com/the-omega-institute/trureturing-experiments/tree/c143d3345c1f615eff018b6398915f6733e8ca3d/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity
[charge-laws]: https://github.com/the-omega-institute/trureturing-experiments/tree/b6a4476bd38c13e31c85078527a3c474ee2ff9cd/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity
[window]: https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge
[heat]: https://github.com/the-omega-institute/trureturing-experiments/tree/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
