# Baryon triality at the saturated operator dimensions

In the specified nineteen-point locking model, take three left-handed light families with common shell character \(r=1\) and assume the residual symmetry \(F\) is exact. The first possible local scalar that violates baryon number has canonical dimension \(15\). If \(B-L\) is also exact, the first dimension is \(18\). The independent integer replay confirms the published counts of **880,335** classes at \((\Delta B,\Delta L,d)=(-3,-1,15)\) and **22,736,718** at \((-3,-3,18)\). For dimension-six \(QQQL\), there are **57** directions before the \(F\) projection and **zero** afterwards. The evidence is a written invariant-theory argument, an exact replay, and inherited interval evidence for the shell comparison. [Original dimension floors][floors] · [Original dimension-15 census][d15] · [Original dimension-18 census][d18] · [Replay](replay.py) · [Certificate](certificate.json)

## Residual charges and the first ordinate

The connected subgroup of the locked \(SU(5)\times SU(10)\) comparison is \(G_6=S(U(3)\times U(2))\), embedded by \(g\mapsto(g,\wedge^2g)\). The integer hypercharge \(6Y=\operatorname{diag}(-2,-2,-2,3,3)\) gives the bridge charges \((-4,1,6)\) on \(CC,CW,WW\). With \(\omega=e^{2\pi i/3}\) and \(R\) the coordinate rotation, the vacuum preserves
\[
F=\bigl(\operatorname{diag}(\omega I_3,I_2),
        \operatorname{diag}(I_3,\omega I_6,1),R^{-1}\bigr).
\]
For three copies with shell character \(r=1\), the \(F\) exponents on \(Q,u^c,d^c,L,e^c,H\) are \((0,2,1,2,2,1)\) modulo three. They equal \(2Y-B=(6Y-3B)/3\) modulo three. The exponent flips on conjugation, and the canonical covariant derivative or gauge curvature carries no extra \(B,L\) or \(F\) charge. Color triality makes \(\Delta B\) integral on gauge singlets. Hypercharge neutrality then makes the total \(F\) exponent \(-\Delta B\bmod 3\). This excludes \(|\Delta B|=1,2\) at every dimension under the exact symmetry, including derivative insertions. After weak breaking a weak gauge compensation gives \(2Q_{\rm em}-B\), with the same rule for electrically neutral color singlets. [Locking and charge table][locking] · [Physical bridge charges][mass]

Three common-character left-handed families are an input. At the first actual positive Riemann zero, the certified unit-charge full-shell cubic has inertia \((3,3,0)\) in each of the three geometric character blocks, giving nine positive directions. The narrower ordinate certificate is \([15914285720325187,15914285720325188]/2^{50}\). The independently certified wider box from the completed all-ordinate replay contains it. With the full positive projection, \(Q_{r=1}^3 L_{s=0}\) has exponent zero and admits the same nonzero local spin, weak and color contraction as single-family \(QQQL\). For the restricted \(r=s=1\) light field table, every \(QQQL\) has exponent two. The exact quantum rule requires preservation by the action, vacuum and measure. The shell rotation in this construction is global. Making it local would require a rotation connection and a compatible measure. [First zero, characters and rank-one vertices][characters] · [First-ordinate certificate][zero] · [All-ordinate replay][allzeros] · [Nonzero Grassmann contraction][grassmann]

## Which dimensions the census covers

Work over the complexified four-dimensional local field algebra of the classical, renormalizable three-generation Standard Model with one Higgs doublet and no light right-handed neutrinos. Count connected Lorentz scalars with canonical field and derivative dimensions. Each nonzero triality-allowed \(|\Delta B|\) needs at least nine quarks or antiquarks. The simultaneous central spin sign \((-I,-I)\) is negative on a Weyl field and positive on bosons and on the vector derivative, so the fermion count is even. At \(d=15\), exactly nine antiquarks and one lepton or antilepton exhaust the budget in the \(\Delta B=-3\) sector. With \(B-L\) conserved, \(\Delta B=\Delta L=-3\) requires at least nine antiquarks and three antileptons. These fill \(d=18\). Both saturated sectors contain only undifferentiated fermions. [Original dimension floors][floors]

For the \(d=15\) sector with \(\Delta L=+1\), let \(q,u,b\) count \(Q^\dagger,u^c,d^c\), so \(q+u+b=9\). Hypercharge neutrality requires \(q+2u=5\) with \(L\), or \(q+2u=4\) with \((e^c)^\dagger\). In the first case the dotted spin count \(q\) is odd. In the second it is \(q+1\), again odd. Both have zero scalar multiplicity. The first gauge-invariant scalar polynomial for \((-3,+1)\) has dimension \(16\). The Higgs insertion in \((N_1\cdot N_2)(N_3\cdot (L H))\) attains it with a nonzero monomial of coefficient \(-1\) in the fixed Grassmann ordering. Here \(LH\) uses the antisymmetric weak contraction and \(N_i=\epsilon^{abc}(u^c_{ia}\cdot d^c_{ib})d^c_{ic}\). A vector covariant derivative adds one dotted and one undotted spin index and has dimension one. Dimension 16 allows such additional ingredients in this charge sector and requires its own operator classification with derivative identities. The census here gives exact dimensions only at the two saturated grades. [Original Higgs witness][book] · [Dimension and charge parity][kobach]

The fixed Grassmann witness \((N_1\cdot N_2)(P_3\cdot e^c)\), with \(P_3=\epsilon^{abc}(u^c_{3a}\cdot d^c_{3b})u^c_{3c}\), has a monomial of coefficient \(-2\) at \(d=15\). The product of one \(QQQL\) contraction per generation has a monomial of coefficient \(64\) at \(d=18\) and its conjugate lies in the counted sector. These witnesses use distinct families for their baryon factors. To see that classical equations of motion and integration by parts leave the two counts intact, evaluate on independent constant Grassmann components of \(Q^\dagger,u^c,d^c,L^\dagger,e^c\) and set all other fields and all positive-order jets to zero. The fermion equations contain derivatives or bosons. The fermion sources in the boson equations are \(B,L\)-neutral bilinears and each contains a field set to zero. The evaluation kills these equations, their differential consequences and divergences with no explicit coordinate dependence. It is the identity on the saturated polynomials, so their classes remain linearly independent. [Grassmann replay][grassmann] · [Classical quotient at dimension 15][d15] · [Classical quotient at dimension 18][d18]

## Exact replay

For \(q+u+b=9\), let \(l\) count \(L^\dagger\) and \(e\) count \(e^c\). Their hypercharges in units of \(1/6\), with the three antiquark hypercharges first, are \((-1,-4,2,3,6)\). Neutrality gives \(q+2u=6+l+2e\). At \(l+e=1\) this leaves nine field contents and at \(l+e=3\) it leaves eighteen. Count independent directions by projecting the corresponding exterior powers of the five field representations onto singlets of color, weak isospin and the two spin factors. The family multiplicity is included in the representation of each field, with no further flavor projection. The \(F\) action is trivial on both counted charge sectors. Hermitian conjugation gives equal counts in the opposite charge sectors.

The replay uses the exterior-power character
\[
\chi_{\Lambda^n V}(g)
=\frac{1}{n!}\sum_{\pi\in S_n}(-1)^{n-\#\mathrm{cycles}(\pi)}
  \prod_{c\in\mathrm{cycles}(\pi)}\operatorname{tr}_V(g^{|c|}).
\]
For cycle lengths \(k\) of the colored factors, multiply the power sums \(\sum_i x_i^k\). The color projection is the Weyl alternant coefficient at \((m,m,m)\), with \(m=1\) for the three colored slots of \(QQQL\) and \(m=3\) for the nine antiquarks. The alternating sum reads the six exponents \(m+i-\pi(i)\) in coordinates \(i=0,1,2\). For each \(SL_2\) factor use the weight-zero coefficient minus the weight-two coefficient of the product of \(z^k+z^{-k}\). In the antifermion orientation the weak and dotted spin factors share the list of cycles from \(Q^\dagger,L^\dagger\). The undotted list uses \(u^c,d^c,e^c\). The \(QQQL\) computation uses its conjugate for the continuous projection and reads the positive-charge exponent from \(Q,L\).

Run in this directory with Python 3.9 or later and the standard library.

~~~sh
python3 -B replay.py | diff -u certificate.json -
~~~

The integer results agree with all nine and eighteen field-content rows of the two public censuses. Of the dimension-18 total, \(162,774\) lie in \((Q^\dagger)^9(L^\dagger)^3\). [Dimension-15 reference rows][d15] · [Dimension-18 reference rows][d18]

## Scope for the four questions

- **Q1.** The fixed bridge hypercharges and one-loop gauge comparisons supply the common conventions. The microscopic Higgs scale and full threshold calculation are open. [Fixed gauge comparison][mass]
- **Q2.** The full positive projection and the restricted three-family projection give different local selection rules. Dynamical selection of the common character, removal of extra chiral modes and construction of the interacting measure remain open. [Character comparison][characters]
- **Q3.** The count concerns the conditional symmetry and the permitted light operator space. Two fixed same-site Yukawa vertices have rank one. Deriving full-rank masses and mixing, a Ward identity on the physical domain, and the physical Wilson coefficients and partial widths still requires the microscopic action. [Yukawa rank and measure][characters] · [Measure domains][locking]
- **Q4.** The fixed gauge and bare-Regge calculation constrains joint matching in its stated truncation. The Lorentzian helicity-two dynamics and physical normalization of gravity and vacuum energy remain open. The original four-question ledger remains \(0/4\) from a common action without posterior fitting. [Gauge and gravity comparison][gravity] · [Original four questions][four]

[floors]: ../../replay/Ω复算说明.md#重子三重性允许的最小重子数破坏算符
[d15]: https://github.com/the-omega-institute/trureturing-books/issues/1819#issuecomment-7238099288
[d18]: https://github.com/the-omega-institute/trureturing-books/issues/1844#issuecomment-7238283963
[book]: https://github.com/the-omega-institute/trureturing-books/blob/9f1237a75a8d1e4fddbbe1b3dfcc8198fefa1432/books/omega-unification/en/ch09-proton-stability-and-baryon-triality.md#L81
[kobach]: https://doi.org/10.1016/j.physletb.2016.05.050
[locking]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[characters]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[zero]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.json
[grassmann]: ../../replay/ch39-baryon-triality-operator-floor.py
[allzeros]: https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates
[mass]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/tree/c143d3345c1f615eff018b6398915f6733e8ca3d/experiments/ch39-omega-research/standalone/ch39-sector-normalization-gauge-gravity
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L381
