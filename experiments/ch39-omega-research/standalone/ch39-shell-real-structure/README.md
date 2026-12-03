# Signed zero ordinates and charge conjugation on the chiral shell

On the grounded nineteen-site shell, \(JK\) implements \(\gamma\mapsto-\gamma\) and preserves each rotation character. The full \(SU(5)\times SU(10)\times C_3\) field list has a center obstruction to a commuting antiunitary. A component-antilinear CP map uses outer conjugation on both gauge factors, inversion of \(R\), and spatial parity on the Weyl kinetic term. This gives a classical covariance test between backgrounds. Identifying them as one physical configuration also requires covariance of the action, domain, quantum measure, and oriented weak readout. The evidence consists of written arguments, exact checks on the finite shell and the Weyl matrices, and outward complex intervals at the first actual Riemann zero. [Common first-zero setup][first] · [Cubic Higgs insertion][higgs]

## Shell and ordinary representations

Write \(R(x,y,z)=(y,z,x)\), \(J(x,y,z)=(y,x,z)\), and let \(K\) conjugate all complex coefficients in the stated site and gauge bases. The checks cover all 270 directed edges, including the signed Berry factor on chord 200. Rotation preserves the two clock addresses and the Berry pair. Reflection preserves the clock addresses and conjugates the Berry pair. In destination rows the signed charge \(q=6Y\) is taken once and
\[
 (JK) H_q(\gamma)(JK)^{-1}=H_q(-\gamma),
 \qquad (JK)R(JK)^{-1}=R^{-1},\qquad (JK)^2=1
\]
on scalar site amplitudes. The first identity holds for every real \(\gamma\) and integer \(q\), with the same \(q\) on both sides. Reflection conjugates the Berry factor again and leaves the clock address intact, so the composite operation inverts just the clock phase. If \(Rv=\omega^r v\), then
\[
 R(JK)v=(JK)R^{-1}v=\omega^r(JK)v.
\]
Pure conjugation \(K\) commutes with the full real permutation \(R\) and exchanges the characters \(r\) and \(-r\). Pure reflection \(J\) also exchanges them. An antiunitary commuting with \(R\) can act inside a single character only at \(r=0\). [Edge proof and density statement][density]

For a gauge representation with center exponents \((a,b)\), a commuting antiunitary on that sector requires \(2a=0\bmod 5\) and \(2b=0\bmod 10\). Indeed it conjugates the scalar by which each central element acts. A commuting antiunitary that can mix multiplets must send each entire center weight space to its negative. The displayed fields have these exponents, using all-left fermion conventions.

| Field | Representation | Center exponents modulo \(5,10\) |
| --- | --- | --- |
| \(\psi\) | \((\bar 5,1)\) | \((-1,0)\) |
| \(\chi\) | \((1,10)\) | \((0,1)\) |
| \(S\) | \((\wedge^2 5,1)\) | \((2,0)\) |
| \(T\) | \((1,\bar{10})\) | \((0,-1)\) |
| \(X,Y\) | \(\operatorname{Hom}(\wedge^2 5,10)\) | \((-2,1)\) |
| \(h\) | \((5,1)\) | \((1,0)\) |

The left spinor list lacks even the conjugate center weight \((1,0)\) of \(\psi\). A spin or shell matrix cannot change this test. An inner gauge automorphism fixes the center, so it cannot implement the required inversion. On each complex gauge factor the required outer class is represented by entrywise conjugation. If an ordinary gauge-equivariant internal Real structure is required, a conjugation-stable module can be obtained algebraically by adjoining \(\bar V\) to \(V\), with the antiunitary exchanging the two conjugate modules. Taking both as independent spinor multiplets adds fields. The Hermitian adjoint or antiparticle of a Weyl field does not supply an independent left-handed conjugate multiplet. [Field and locking data][geometry]

## The twisted lift and the locking background

In the tensor product of the site and gauge bases use one coefficient conjugation, with the automorphism
\[
 \alpha(g,b,R^k)=(\bar g,\bar b,R^{-k}).
\]
For a link from \(x\) to \(y\) in four-dimensional spacetime the candidate maps its group element to \(\alpha(L_{xy})\) at the parity-reflected ordered link. Here \(x,y\) are spacetime points and \(s\) denotes a shell site. In a real wedge basis \(\overline{\wedge^2 g}=\wedge^2\bar g\), so
\[
 \overline{b\,X_{Js}(\wedge^2 g)^{-1}}
   =\bar b\,\overline{X_{Js}}(\wedge^2\bar g)^{-1}.
\]
The formula holds for \(Y\) as well. With \(P(t,\mathbf x)=(t,-\mathbf x)\), the bosonic map sends
\[
 (X,Y,h)_s(x)\ \longmapsto\
       \big(\overline{X_{Js}(Px)},\overline{Y_{Js}(Px)},\overline{h_{Js}(Px)}\big).
\]
It acts on each field individually. The twists of the gauge indices follow the original representations at the transformed link. In particular, in the broken hypercharge group the external hypercharge link is conjugated by the automorphism. The internal hopping identity above compares fixed representation labels \(q\) at opposite clock heights.

Let \(c=(13,13,23)\) and set \(x_s=f_{19,1}(s)\), \(y_s=f_{19,0}(s)\). Then \(x_{R^k c}=\omega^{-k}\) and \(x\) vanishes off that orbit. The real \(y\) is \(-5\) on the orbit and \(1\) at the other grounded sites. Since \(Jc=c\) and \(JR^k=R^{-k}J\), one has \(x_{Js}=\bar x_s\), \(y_{Js}=y_s\), and \(\bar x_{Js}=x_s\). For the source color projector \(P_C\) and its complement \(Q_C\), the specified representatives
\[
 X_s=v x_s P_C,\qquad Y_s=v y_s Q_C,\qquad h_s=h_0\bar x_s e_5
\]
therefore map to \(X_s,Y_s,\overline{h_0}\bar x_s e_5\), with \(v\) real. A real neutral Higgs ray is fixed. Their \(R\)-exponents are \(1,0,2\), respectively, before and after the twisted transformation. The site matrix \(-5\operatorname{diag}(x_s)\) of the real Higgs source is fixed by \(J\bar B J=B\). This gives the same fixation of its specified one-orbit bilinear in the paired character frames. [Locking profiles and vertices][geometry] · [Higgs pencil][higgs]

With \(A=\operatorname{diag}(\omega I_3,I_2)\) and \(B_g=\operatorname{diag}(I_3,\omega I_6,1)\), the residual element \(F=(A,B_g,R^{-1})\) goes to \(F^{-1}\). The electromagnetic residual generator also goes to its inverse because its extra weak factor is diagonal with entries \(\omega,\omega^{-1}\). An antiunitary preserving the character space via this inverse pullback and a conjugate field carrying the negative character describe different operations. The fixed \(r=1\) all-left assignments give residual exponents \((0,2,1,2,2)\) on \((Q,u^c,d^c,L,e^c)\) and \(1,2\) on the weak and colored Higgs components. The \(QQQL\) operator and its adjoint have exponents \(2,1\), so both remain excluded by exact \(F\) on any domain with an \(F\)-preserving quantum measure. Inversion preserves this selection condition. The selected measure on the broken, conjugate-paired domain and the obstruction on a separate rough-background domain in the source require separate treatment in a full CP descent. [Baryon character test][baryon] · [Measure domains][geometry]

## Weyl spin and weak-current orientation

At a fixed spacetime point an antilinear Lorentz intertwiner on one Weyl representation would identify the two inequivalent irreducible representations \((\tfrac12,0)\) and \((0,\tfrac12)\) of \(\mathrm{Spin}^+(1,3)\). An elementary check writes the rotation-compatible intertwiner as a scalar times \(\epsilon K\), where \(\epsilon=i\sigma_2\), and then tests a boost \(\exp(\eta\sigma_3/2)\). This intertwiner inverts the boost and preserves the rotation action. It can implement the CP lift with parity, which also inverts the boosts. This is a statement about a CP lift, with time held fixed. A time-reversal lift would act on spacetime and requires a separate symmetry test.

On two-component left Weyl fields use the local component rule
\[
 (\Theta\lambda)_s(x)=\epsilon\,\overline{\lambda_{Js}(Px)}.
\]
The factor \(\epsilon\) intertwines the parity-pulled Weyl symbol since \(\epsilon\sigma_i^*\epsilon^{-1}=-\sigma_i\). With the twisted links this gives the continuum kinetic covariance between CP-transformed backgrounds. The rule acts on one left Weyl field through its conjugate components. Its right-helicity antiparticle belongs to that same field and couples to the conjugate weak current. Component conjugation here is antilinear. The usual CP operator on the Lorentzian quantum state space is unitary. A genuine Wigner antiunitary at fixed time, commuting with the Hamiltonian, reverses the sign of \(i\) in the time evolution and needs a time-reversal interpretation or additional descent data.

The displayed spin lift satisfies \(\Theta^2=-1\) on a Weyl field and induces an involution on even observables. A constant intrinsic phase leaves the square intact. If one tries to cancel it by a unitary flavor matrix \(U\) acting inside a multiplicity \(m\), the condition is \(U\bar U=-I_m\), impossible for odd \(m\) by determinants. Thus this construction on a single three-family carrier gives a fermion-parity extension, not a square-\(+1\) fiberwise Real structure on the spinors. A literal involution on a pair of distinct fibers would need compatible inverse lifts, or an additional structure canceling the spin square. An ordinary spacetime-internal realization that commutes with the Lorentz group and the ordinary gauge group would also require the missing Lorentz and gauge conjugate sectors. No choice of such lift on the interacting lattice projector and measure follows from the continuum symbol.

In a common weak basis with canonical kinetic terms let \(V\) be the quark charged-current matrix and let \(P_i^u,P_j^d\) be the rank-one left mass projectors. In independent left frames a weak-current identification \(G\) gives the same readout by inserting \(G P_j^d G^\dagger\) in place of each \(P_j^d\). CP transforms \(G\) and the left mass matrices by conjugation, with the corresponding unitary basis changes on the up and down spaces. With conventional intrinsic phases, the matter current \(j_+^\mu(V)=\bar u_L\gamma^\mu Vd_L\) at \(x\) goes to \(-P^\mu{}_\nu j_-^\nu(\bar V)\) at \(Px\), where \(j_-^\nu(\bar V)=\bar d_L\gamma^\nu V^{\mathsf T}u_L\). Here the weak link and charged source transform too. This formula follows from conjugating the two Weyl spinors, reversing their Grassmann order, and using \(\epsilon\sigma_i^*\epsilon^{-1}=-\sigma_i\).

Comparing the two CP-related theories in the same charged-current convention, \(V_-=\bar V_+\) up to mass eigenstate rephasings, with spectra ordered by nondegenerate masses. All \(|V_{ij}|^2\) agree and
\[
 J_{\rm CKM}(-\gamma)
 =\Im\operatorname{Tr}(P_u^- P_d^- P_c^- P_s^-)
 =-J_{\rm CKM}(+\gamma).
\]
The analogous conjugation holds for lepton charged currents when their kernels and readout are CP-related. The exact control \(V_{jk}=\omega^{jk}/\sqrt3\) for \(0\le j,k<3\) has the \((0,1;0,1)\) plaquette \(\omega/9\), giving \(J=\sqrt3/18\); its conjugate has \(J=-\sqrt3/18\). These are synthetic controls for the readout, with no physical fit. In the pinned arithmetic three-line space with a common canonical weak current and the reflection-odd real-polynomial Higgs pencil, the transported derivative at the reflected height is the complex conjugate. In a \(JK\)-real frame the difference is purely imaginary. The two left squared-mass matrices are real and the pinned signed \(J_{\rm CKM}\) vanishes. The positive spectral spaces need a different comparison because \(JK\) exchanges the two sign projectors at a given height. This is a carrier-specific obstruction and does not imply zero \(J\) for every locked action. [Projected Higgs pencil and 1 TeV comparisons][higgs] · [First-zero common cubics][first]

## Physical descent and the four original questions

For any real polynomial \(f\), set \(D_\gamma=f(H_q(\gamma))-f(H_q(-\gamma))\). Then \(D_{-\gamma}=-D_\gamma\) and \(JK\,D_\gamma(JK)^{-1}=D_{-\gamma}\). The positive eigenspace at \(+\gamma\) is mapped to the positive eigenspace at \(-\gamma\), which is the negative eigenspace at \(+\gamma\) when both are written in the fixed site frame. At a nonsingular point there are no \(JK\)-fixed vectors of \(D_\gamma\) in its positive eigenspace on a single fiber. An antiunitary at fixed \(\gamma\) that is to commute with the signed mass assignment cannot be this \(JK\). The replay certifies inertia \((3,3,0)\) on all three characters for \(q=1\), and on \(r=1\) for \(q=-4,2,-3,6\), for the cube at the first actual ordinate. The source explains the density-one claim and why it provides no uniform positive gap. [First-zero certificate](certificate.json) · [Density proof and gap scope][density]

A physical identification of \(\pm\gamma\) would require an exact equivalence of the complete theories, with the same microscopic couplings after the allowed field transformations. In a lattice definition, this includes the local action and links, the Weyl kernel and its chiral projector, an invariant admissible domain, the phase of the fermion measure and the transformation of any orientation-odd terms. It also requires a consistent square on the quantum fields or the corresponding fermion-parity extension. An observable descends when its branch representatives obey \(O_{-\gamma}\Theta=\Theta O_{+\gamma}\). For experiments this requires transporting the preparation, spacetime orientation and current probes along with the fields. With a fixed laboratory orientation and fixed identification of the charged currents, a nonzero signed CP asymmetry distinguishes the two backgrounds. Restricting the physical algebra to its CP-even part would lose that readout. Gauging or identifying spacetime orientation would need its own definition and anomaly check. On a two-element orbit, consistent descent allows one representative of the paired fibers and preserves their single-fiber field count. Keeping both as independent simultaneous sectors doubles this content before any constraint or dynamics removes it. The shell construction does not decide which quantum theory is realized.

A CP-symmetric statistical mixture is a different operation. A CP-odd readout with opposite means \(j,-j\) in matched preparations has average \((2p-1)j\) for weights \(p,1-p\), hence zero at equal weight. This is an average of measured expectations. Averages of Yukawa matrices need not give the same spectrum, mixing, or quartic readout. The neutral return at \(c\) in the prime-19 experiment already depends on \(\cos(\gamma\log19)\). Its even weight and even readout can be evaluated over one ordinate from each arithmetic pair without changing the normalized statistic. They supply no charged-current, anomalous-measure, or orientation test. [Neutral prime-19 return][prime]

| Original question | Scope |
| --- | --- |
| Q1 | The specified Higgs ray and locking background transform explicitly. The gauge thresholds, Higgs pole mass and \(v/M_P\) still require the shared action. |
| Q2 | The center and Lorentz obstructions exclude the untwisted internal lift. The first-zero computation supplies shell multiplicities. Interacting Weyl locality, admissibility, measure descent, the unique index three, and mirror exclusion remain open. |
| Q3 | The weak-current transformation, the arithmetic-carrier CP obstruction, and the residual \(F\) inversion are fixed. The observed Yukawa, CKM and PMNS data, neutrino operator and quantum baryon-violation amplitude still require the shared action and its measure. |
| Q4 | No spacetime dynamics is constructed. The physical graviton, \(G_N\), and radiatively stable positive vacuum energy remain open. |

The overall status is **0/4** by the original same-action, no-post-hoc-fit criterion. [Original questions][questions]

## Replay

Use Python 3.12 and python-flint 0.9.0. Save the [pinned graph source][graph] as `graph.py` alongside this directory's replay and certificate. The replay verifies the byte digest, rebuilds the exact edge and profile symmetries, tests the center and Weyl matrices, checks the synthetic weak-current control and recomputes the actual-zero bracket and inertia. It runs at 256 and 320 bits with identical output.

~~~sh
set -o pipefail
python3 -B replay.py graph.py --bits 256 | diff -u certificate.json -
python3 -B replay.py graph.py --bits 320 | diff -u certificate.json -
~~~

[first]: https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[baryon]: https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md
[density]: https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[graph]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
