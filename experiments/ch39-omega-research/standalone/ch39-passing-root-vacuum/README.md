# Proper-time vacuum and Einstein coefficients at the passing gauge root

The unique purely induced cutoff that reproduces measured Newton normalization is \(Q=1.280271172\,M_P\). The Euclidean Einstein term has the physical sign and the loop volume density is approximately \(-4.214724018\times10^{76}\,\mathrm{GeV}^4\), giving \(\Lambda G=-47.6763342\) at zero absolute volume offset. Positive induced inverse Newton coefficient and positive loop density coexist for \(0<Q<Q_{R,-}\), where \(Q_{R,-}\simeq1.0260\times10^{15}\,\mathrm{GeV}\). The heaviest charged state has mass \(m_c\simeq2.6347\times10^{15}\,\mathrm{GeV}\). Every \(Q\ge m_c\) yields negative loop density. The evidence is a conditional written proof with directed Arb enclosures for the parity-even, minimal, one-loop determinant on a fixed external metric. [Gauge anchor][gauge] · [Proper-time prescription][gravity] · [Certificate](certificate.json)

## Spectrum and exact traces

Use the \(u=1\) solution around \((a,b)=(2.45184315645915346,-0.25942912575946915)\). The anchor replay uses the 19-site grounded Behrend shell with directed hops in \(H[\mathrm{end},\mathrm{start}]\) and the independent 49-point monic cubic \(p(t)=t^3-40.2404526977040\ldots t^2+515.231725327827\ldots t\). It certifies the eigenvalues of \(p(A_q(a,b))-p(A_q(-a,-b))\) and physical masses at the fitted \(s\in[74360441291581.58,74360441291581.59]\,\mathrm{GeV}\). The locking scale \(v\) lies in \([760578745021003.05,760578745021003.06]\,\mathrm{GeV}\). The new replay uses the certified mass intervals directly. Each Dirac eigenvalue of the \(X,E,C\) sectors is counted with representation dimension \(3,1,6\), respectively. The 45 Weyl components are massless at the electroweak-symmetric background. [Mass and scale intervals][mass-data]

Use \(g_5=g_{10}=2g_{\rm low}\simeq1.23928045924\). The 12 unbroken vectors are massless. The 111 massive vectors have squared masses in units of \(v^2\) of \(4g_5^2\) (12), \((2-\sqrt2)g_5^2\) (12), \((2+\sqrt2)g_5^2\) (12) and \(g_5^2\) (75). The exact matrix scalar Hessian has 112 nulls and squared masses \(2\) (66), \(4\) (49), \(5-\sqrt{13}\) (24), \(5+\sqrt{13}\) (24), \(6\) (96), \(10\) (14), \(12\) (14) and \(48\) (1), also in units of \(v^2\). Of the nulls, 111 enter the massive vector determinants as Goldstones. One singlet and the four light real Higgs directions are massless. The Higgs color partner supplies six more real scalar directions of mass \(v\). The 299 physical scalars have total squared mass \(1506v^2\). The \(48v^2\) scalar is neutral under all three unbroken factors. The \(12v^2\) block carries hypercharge and all vector and Dirac squared masses are below \(12v^2\). Thus \(m_c=\sqrt{12}\,v\) and the largest physical mass is \(\sqrt{48}\,v\). [Counting and exact source replays][averaged]

Let \(c_i=m_i^2/v^2\), \(y=Q^2/v^2\) and \(E_j(w)=\int_1^\infty e^{-wt}t^{-j}dt\). Define \(S_0=\sum_i g_i E_3(c_i/y)\) and \(S_R=\sum_i\alpha_i E_2(c_i/y)\). The signed pairs \((g_i,6\alpha_i)\) per field are \((2,-4)\) for Maxwell, \((3,-3)\) for a massive vector, \((1,1)\) for a real scalar, \((-2,1)\) for Weyl and \((-4,2)\) for Dirac. In background Feynman gauge a massive vector combines one one-form and one Goldstone with minus two real ghost equivalents. Each unbroken vector combines the one-form with minus two ghosts. With sums over massive vectors \(V\), physical scalars \(s\) including zero modes, and Dirac components \(D\),
\[
\begin{aligned}
S_R(y)&=-8-\tfrac12\sum_V E_2+\tfrac16\sum_s E_2+\tfrac{45}{6}+\tfrac13\sum_D E_2,\\
S_0(y)&=12+3\sum_V E_3+\sum_s E_3-45-4\sum_D E_3 .
\end{aligned}
\]
The massless total signed weights are \((-61,2)\) and the ultraviolet totals are \((446,23)\) in \((g,6\alpha)\) units. [Heat-coefficient conventions][gravity]

## Dimensions and observed Newton normalization

Write the local Euclidean action as \(\int\sqrt g\, [\,\rho_{\rm off}+\rho_{\rm loop}-M_P^2(b+K_{\rm ind})R/(16\pi)\,]\), where
\[
\rho_{\rm loop}=-\frac{Q^4S_0}{32\pi^2},\qquad
K_{\rm ind}=\frac{Q^2 S_R}{2\pi M_P^2},\qquad
M_P=G_{\rm meas}^{-1/2}=1.22089\times10^{19}\,\mathrm{GeV}.
\]
Here \(M_P\) is the unreduced Planck mass. The volume coefficient has mass dimension four. The induced prefactor of \(-R\) is \(Q^2S_R/(32\pi^2)\) of mass dimension two. \(K_{\rm ind}\) and \(b=G_{\rm bare}^{-1}/M_P^2\) are dimensionless. At positive net Einstein coefficient \(b+K_{\rm ind}\), \(\Lambda G_{\rm eff}=8\pi(\rho_{\rm off}+\rho_{\rm loop})/[M_P^4(b+K_{\rm ind})^2]\). At measured Newton normalization \(b+K_{\rm ind}=1\), this equals \(\Lambda\ell_P^2\) in \(\hbar=c=1\) units. [Local action convention][gravity]

| Cutoff | \(S_R\) | \(S_0\) | \(K_{\rm ind}\) | \(\rho_{\rm loop}\) in \(\mathrm{GeV}^4\) |
| --- | ---: | ---: | ---: | ---: |
| \(Q=M_P\) | \(3.833324186\) | \(222.9999919\) | \(0.610092493\) | \(-1.56877720\times10^{76}\) |
| \(Q=Q_N\), pure induction at measured \(G\) | \(3.833327593\) | \(222.9999950\) | \(1\) | \(-4.21472402\times10^{76}\) |
| \(Q=m_c=\sqrt{12}v\) | \(-5.084454\) | \(120.567842\) | \(-3.7686085\times10^{-8}\) | \(-1.83958980\times10^{61}\) |
| \(Q=\sqrt{48}v\) | \(-1.516582\) | \(187.431368\) | \(-4.4963765\times10^{-8}\) | \(-4.57563912\times10^{62}\) |

At \(Q_N\simeq1.5630702712\times10^{19}\,\mathrm{GeV}\) the prefactor of \(-R\) is \(2.965399553\times10^{36}\,\mathrm{GeV}^2\). To show uniqueness set \(x=Q^2/M_P^2\), \(z_i=m_i^2/M_P^2\), \(A=\sum_i\alpha_i=23/6\), \(A_+=404/6\) and \(A_{\rm abs}=785/6\). The equation \(K_{\rm ind}=1\) requires \(x\ge d=2\pi/A_+\), since \(E_2(w)\le1\). The identity \((xS_R)'=\sum_i\alpha_i e^{-z_i/x}\) gives \((xS_R)'\ge A-A_{\rm abs}\max z_i/d>0\) there. The replay brackets the crossing and verifies \(S_0\ge223-656\max z_i/d>0\) on \(x\ge d\). The earlier Regge identification based on the same ordinate contains a factor growing as \(\gamma^2\) in \(b\). Carrying it to the strict \(u=1\) height limit gives a divergent bare coefficient. The induced correction is bounded below by \(-3.5066\times10^{-5}\) for every positive cutoff, using \(E_2(w)\ge1-2\sqrt{w}\) and completing the square in \(\sqrt{x}\). [Certificate](certificate.json) · [Height-dependent Regge hypothesis][regge]

## Cutoff ranges and absolute volume

Set \(V(y)=y^2S_0(y)\) and \(J(y)=yS_R(y)\). Their derivatives are \(V'(y)=y\sum_i g_i e^{-c_i/y}\) and \(J'(y)=\sum_i\alpha_i e^{-c_i/y}\). At \(0<y\le1/8\) the massless terms and the positive massive terms evaluated at \(1/8\) bound \(S_0\) above by a negative number. The massless terms and negative massive terms at \(1/8\) bound \(S_R\) below by a positive number. On finite intervals the replay uses mesh \(1/32\) and endpoint values of the monotone kernels with directed mass intervals. It proves \(S_0<0\) on \([1/8,2]\), \(S_R>0\) on \([1/8,7/4]\), \(J'<0\) on \([7/4,2]\) and \(S_R<0\) on \([2,72]\). For \(y\ge2\) the positive part of \(V'(y)/y\) is bounded below by its value at 2, which exceeds the full negative weight 210. For \(y\ge72\), \(6J'\ge23-\sum_{\alpha_i>0}6\alpha_i c_i/y>0\). The unique volume crossing and the two curvature crossings have the following brackets. [Replay](replay.py) · [Certificate](certificate.json)

| Crossing | Certified interval for \(y\) | Approximate \(Q\) in \(\mathrm{GeV}\) |
| --- | --- | ---: |
| \(Q_{R,-}\) | \((1.8196793,1.8196796)\) | \(1.02598646\times10^{15}\) |
| \(Q_0\) | \((2.3180466,2.3180469)\) | \(1.15799125\times10^{15}\) |
| \(Q_{R,+}\) | \((85.98124,85.98128)\) | \(7.0525485\times10^{15}\) |

At zero offset, positive density holds on \(0<Q<Q_0\) and vanishes at \(Q_0\). Positive induced Einstein prefactor holds on \(0<Q<Q_{R,-}\) and \(Q>Q_{R,+}\). Their positive overlap ends at \(Q_{R,-}\). The purely induced measured normalization falls outside that overlap. With an independent bare Einstein coefficient set to \(b=1-K_{\rm ind}(Q)\), the zero-offset cutoff range for positive density and measured \(G\) is \(0<Q<Q_0\), with \(Q_0\) included for nonnegative density.

The hard-cutoff responses of the heaviest charged state at \(Q_0\) are \(e^{-m_c^2/Q_0^2}\simeq0.0056462\) and \(E_1(m_c^2/Q_0^2)\simeq0.0009336\). Both increase with cutoff. The benchmark for resolving every charged state, \(Q\ge m_c\), requires at least \(e^{-1}\) and \(E_1(1)\), respectively. The pinned mean-response bounds also exclude reaching either benchmark by a positive cutoff mixture with finite coefficients, zero volume offset and positive net Newton sign. The published gauge fit uses logarithmic thresholds with specified finite terms and coupled light running. Replacing these thresholds with the proper-time \(F^2\) kernel calls for its own three matching equations. [Mean response theorem][averaged] · [Gauge scheme][gauge]

The literal tree potential and Higgs portal have zero value on this background with zero additive constant. The calculation sets \(\rho_{\rm off}=\rho_{\rm bare}+V_{\rm tree}=0\) and keeps the absolute determinant volume term. Subtracting the value of the tree potential at the symmetric origin would add \(-19v^4\simeq-6.35814\times10^{60}\,\mathrm{GeV}^4\). At \(Q_N\), reproducing \(c_{\rm obs}=\Lambda G=10^{-122}\) would require
\[
\rho_{\rm off}=-\rho_{\rm loop}(Q_N)+\frac{c_{\rm obs}M_P^4}{8\pi}
\simeq 4.214724018\times10^{76}\,\mathrm{GeV}^4+8.84\times10^{-48}\,\mathrm{GeV}^4,
\]
where the small addend is relative to the exact cancellation value. At \(Q=m_c\) a fitted \(b\simeq1+3.7686085\times10^{-8}\) restores measured \(G\). A positive offset of at least \(1.8395898\times10^{61}\,\mathrm{GeV}^4\) to the displayed precision would still be needed for nonnegative density at any \(Q\ge m_c\), since \(V\) strictly increases there. The absolute offset and the bare Einstein coefficient remain independent of the flat-space fit. Nonminimal curvature couplings and a loop-shifted scalar and metric saddle require separate input. At \(Q_N\) the formal Einstein-only equation \(R=4\Lambda\) would give \(|R|/Q_N^2>100\), beyond the small-curvature regime of the local truncation. [Tree potential and effective action][gravity]

## Original Chapter 39 questions

| Question | Scope at this root and remaining derivation |
| --- | --- |
| Q1. Gauge threshold closure and the Higgs scale | The anchor certifies the fitted absolute gauge match and nine heavy masses in its window. The microscopic action must select the background, phases and mass unit, give all gauge thresholds in one scheme, and predict the light Higgs mass, quartic and electroweak scale. |
| Q2. Four-dimensional chiral operator and three generations | The three-family Weyl census is an input. A nonperturbative interacting chiral measure, mirror exclusion and a mechanism selecting exactly three generations remain open. |
| Q3. Light flavor and baryon selection | The bridge masses enter the vacuum and Einstein traces. Light Yukawa matrices, CKM and PMNS parameters, the neutrino mass operator and the dimension-six baryon-violating coefficient or all-orders selection rule require independent derivation. |
| Q4. Lorentzian gravity and positive vacuum curvature | The calculation supplies a conditional incompatibility at the fitted gauge point. The original target requires massless Lorentzian helicity-two propagation, an independently fixed regulator and absolute Einstein and volume terms, and a controlled saddle yielding the observed positive dimensionless curvature. |

Complete first-principles answers from a single action at this root remain **0/4**. [Original questions][questions]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The replay checks SHA-256 of the passing-root certificate and the two exact spectrum sources. The optional offline argument is **--pins DIRECTORY**, with inputs under their commit IDs and paths relative to the research directory. The separate anchor replay reconstructs the mass certificate from the shell and the 49-point cubic. The new certificate reports outward integer multiples of the powers of ten in its keys, with decimal endpoint strings for the root brackets. [Anchor replay][gauge-replay]

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[mass-data]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/certificate.json
[gauge-replay]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/replay.py
[averaged]: https://github.com/the-omega-institute/trureturing-experiments/blob/6be7e2c2b92400e8076ec07e8982b434d77cad57/experiments/ch39-omega-research/standalone/ch39-averaged-charged-resolution/README.md
[gravity]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
