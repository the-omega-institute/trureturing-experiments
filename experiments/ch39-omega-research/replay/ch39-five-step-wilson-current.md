# Hypercharge current response of the five-step Wilson kernel at the 35th zero

The finite Wilson determinant on the original two-clock weak background has a nonzero connected hypercharge Hessian in a polarization invisible to plaquettes \(12\) and \(15\). The calculation uses the 35th actual positive zeta ordinate, the period-16 marked torus, four independent forward-link angles and the original ordered fifth link. It evaluates the entire \(4\times4\) Hermitian Fourier Hessian at \(k=(2\pi/16)(0,0,1,-1)\) with a contact term. The scope is a vectorlike Gaussian extension of the existing background. [Two-loop source and bare action][two] · [Five-family reconstruction][five] · [Archived Wilson kernel][kernel]

## Finite action and normalization

Let \(T_j f(x)=f(x+e_j)\), where \(e_1,\ldots,e_4\) are the coordinate directions and \(e_5=-\sum_{j=1}^4e_j\). The zero-source weak background in a doublet is
\[
 W=(U,V,U^\dagger,V^\dagger,(UVU^\dagger V^\dagger)^\dagger).
\]
The two rotation generators have inner product \(\sqrt{8741547/12563572}\). The clock phase for \(d=724,804\) is \(\gamma_{35}[\arccos(1-d/1734)-\arccos(1-244/1734)]\) radians. The same Clifford frame and weak links are taken directly from the archived Bloch operator. Its ten weak plaquette half-traces are checked against the intervals of the bare calculation. Weak singlets use the trivial weak connection. Color links are trivial. The shell provides the two directions and angles through these transport matrices. The integral is over the torus fermions. [Clock geometry and original connection][wiring] · [Bare interval data][weights]

The independent external source is the angle \(A_i(x)\) for unit charge, with
\[
 A_5=-T_5(A_1+T_1 A_2+T_1T_2 A_3+T_1T_2T_3 A_4).
\]
For charge \(q=6Y\) define \(F_j(A)=e^{iqA_j(x)}W_jT_j\). The one-particle matrix and its Hermitian version are
\[
 X(A)=(5-m)I+\frac12\sum_j[(\gamma_j-I)F_j(A)+(-\gamma_j-I)F_j(A)^\dagger],
 \qquad H(A)=\Gamma_5 X(A),\qquad m=139/40.
\]
Here \(\gamma_j\) are the archived five Clifford directions, with \(\{\gamma_i,\gamma_j\}=2(\delta_{ij}-1/5)I\). The shift \(-m I\) is the fixed archived Wilson regulator convention. We give \(X\) a Gaussian integral over independent Dirac Grassmann fields and include one copy of the ordinary \(Q,u^c,d^c,L,e^c\) representation list. Taking the Gaussian integral of \(X\) with these fields is the extension assumed here. The archive uses \(X\) to construct the overlap projector, and the two Maxwell calculations specify a bosonic Wilson action. No common physical fermion measure is supplied by those two Maxwell calculations. The present extension adds no adjustable mass or fitted scale. [Wilson and overlap conventions][kernel] · [Representations and \(\mathbb Z_6\) descent][two]

The pairs \((q,d_3)\) for the weak doublets are \((1,3),(-3,1)\). For the singlets they are \((-4,3),(2,3),(6,1)\). Thus the charge-squared multipliers with the weak matrix already traced are \(12\) and \(96\), respectively. The full trace of \(q^2\) over the internal representation is \(2\cdot12+96=120=36(10/3)\). The field \(A\) is the same unit-charge field as for the normalized \(Q\) plaquette. In the continuum field convention \(T_1=\sqrt{3/5}\,Y\), the corresponding source is \(\sqrt{60}\,A\) and the Hessian with respect to that source is divided by 60. Here the source and momenta are in lattice units.

## Connected derivative and the Ward identity

Write \(Z(A)=\prod_f \det X_f(A)^{d_3(f)}\), with \(X_f\) already acting on its spin and weak indices. The bare action can be added at the same fixed background. The fermion part is
\[
 \Gamma_F(A)=-\log[Z(A)/Z(0)] .
\]
The gap and determinant sign checks described below make this expression real and analytic near zero source. Its mixed Hessian on two variations \(a,b\) is
\[
 D_aD_b\Gamma_F=\sum_f d_3(f)\left[
 \operatorname{Tr}(G H_a G H_b)-\operatorname{Tr}(G H_{ab})\right],\qquad G=H^{-1}.
\]
Equivalently this is \(\langle D_aD_b S_F\rangle-\langle D_a S_F D_b S_F\rangle_c\) with \(S_F=\bar\psi X\psi\) and normalized Berezin integral. The first matrix trace is the contribution of the connected covariance with its fermion sign, and the second is the contact or seagull. Both are required by differentiation of the same exponential link source.

For a periodic real site field \(\lambda\), adding \(d\lambda=(T_i-1)\lambda\) to the four independent links adds \((T_5-1)\lambda\) to the fifth. This follows by telescoping the ordered path. With \(C=iq\,\operatorname{diag}(\lambda)\), the change \(A\mapsto A+s d\lambda\) conjugates \(H\) by \(e^{-sC}\) on the left and \(e^{sC}\) on the right. This proves invariance for finite site transformations. It also gives \(H_a=[H,C]\) and \(H_{ab}=[H_b,C]\) for \(a=d\lambda\). Cyclicity yields the exact contact cancellation
\[
 \operatorname{Tr}(G[H,C]G H_b)
 =\operatorname{Tr}([C,G]H_b)=\operatorname{Tr}(G[H_b,C]).
\]
Thus the kernel annihilates the site-gradient column \(d(k)=(e^{ik\cdot e_i}-1)_{i=1}^4\). The identity holds at every momentum with both contacts and covariance evaluated at the same sources.

## Fourier sum and finite enclosures

Put \(r_j(p)=e^{ip\cdot e_j}\), \(B_j=\Gamma_5(\gamma_j-I)W_j/2\), and \(G_p=H(0;p)^{-1}\). The constant \(H\) block is \((5-m)\Gamma_5\), to which each direction adds \(B_j r_j(p)+B_j^\dagger\overline{r_j(p)}\). A source \(b_j e^{ik\cdot x}\) maps a fermion momentum \(p\) to \(p+k\) with vertex
\[
 V_b(p+k,p)=iq\sum_j b_j[B_j r_j(p)-B_j^\dagger\overline{r_j(p+k)}].
\]
Its fifth amplitude is obtained from the ordered closure. In the mixed derivative with \(\overline{a_j}e^{-ik\cdot x}\) the second vertex at \(p\) is
\[
 H_{a b}(p,p)=-q^2\sum_j\overline{a_j}b_j[B_j r_j(p)+B_j^\dagger\overline{r_j(p)}].
\]
The Hessian per torus site uses \(16^{-4}\) times the sum of both traces over \(p\). Equivalently it is the Hessian on unitary Fourier modes. A real unit amplitude source \(\sqrt2\,\mathrm{Re}(b e^{ik\cdot x})\) has that same second variation per site. The original sinusoid without \(\sqrt2\) has half the second variation. The matrix seagull determines even the variation of a backward link because the exponential is then conjugated and based one step earlier.

The replay certifies a positive determinant on every Wilson block at zero source, with no zero blocks among the \(65{,}536\) doublet and \(65{,}536\) singlet momenta. \(\det\Gamma_5=1\) for both block sizes. By continuity the determinant is positive in a neighborhood of zero source on the full finite torus. The table gives outward enclosures per site for \(b=(1,0,0,0)\).

| Contribution | Second variation |
| --- | --- |
| Fermion bubble | \([-97.430276709,-97.430276708]\) |
| Fermion contact | \([115.665503816,115.665503817]\) |
| Complete fermion Hessian | \([18.235227107,18.235227108]\) |
| Separate ten-term bare Hessian | \([0.316646312,0.316646313]\) |

In the unnormalized longitudinal direction \(b=d(k)\), the contact lies in \([18.509835069,18.509835070]\), and the bubble is its exact negative. The full fermion matrix has rank three at this \(k\). Its first three leading principal minors are positive, with lower bounds \(18\), \(249\) and \(1434\) obtained by interval substitution of the JSON entries into the determinant formulas. Together with the Ward null line this also proves positivity on the quotient. Writing \(K_F\) and \(K_W\) for the two Hessians, the determinant comparison
\[
 (K_F)_{11}(K_W)_{33}-(K_F)_{33}(K_W)_{11}\in(-0.662,-0.661)
\]
follows directly from the diagonal enclosures. Thus even a single rescaling of the known bare Hessian fails at this momentum.

## What the retained plaquettes measure

The two proposed rows vanish at this \(k\) since \(r_1=r_2=r_5=1\). In particular \(b=(1,0,0,0)\) is transverse and its two loop phases vanish identically even at finite amplitude. An arbitrary smooth effective action determined only by those two phase fields has zero second variation there. The interval above disproves that representation for this fermion determinant. The arithmetic rank jump in the two corrected zero readouts acts on the same two source channels and leaves this mode invisible.

Either certified five-family set separates links modulo the gauge line at every \(k\ne0\). Consequently it can express this calculated kernel once the determinant has furnished the response coefficients. For the measured map \(R\), write \(K=R^*(R^+)^*KR^+R\), where \(+\) denotes the Moore–Penrose inverse and the Ward identity gives \(K d=0\). The measured phases alone supply \(R\). They leave the Hermitian form on its image undetermined. For example adding any real multiple of the original gauge-invariant Maxwell term to a response preserves the Ward condition and all phase readings and shifts the transverse Hessian by the stated multiple of the bare matrix. For the declared Gaussian determinant division by \(Z(0)\) fixes the field-independent subtraction and the reported numbers include zero extra Maxwell counterterm. A physical matching condition would independently fix any local gauge kinetic subtraction and the physical value of the external momentum. [Original reconstruction and curvature kernel][five]

## Zero modes and scope for the four questions

The Fourier inversions certify that the finite \(X\) has no zero modes in either the doublet or singlet sector of this test. The Wilson kernel and the massless overlap \(D_{\rm ov}=I+\Gamma_5\operatorname{sgn}H\) have different zero conditions. In a weak singlet with periodic spin structure and trivial color and hypercharge background, \(X(0;0)=-mI\), hence \(D_{\rm ov}(0;0)=0\) on all four spin components. In fact these are the only weak-singlet overlap modes on this grid. For a zero all five sines of the step phases must agree and the Wilson scalar must be negative. Equal sines force each phase index to be \(n\) or \(8-n\bmod16\). If \(t\) of the five indices take the second value, closure gives \((5-2t)n+8t=0\bmod16\). The odd coefficient forces \(n=0\) or \(8\). The number of phases equal to \(\pi\) is then even. The unshifted Wilson scalar is \(0,4\) or \(8\), and only \(0\) lies below \(m=139/40\). Together the seven weak-singlet color copies furnish 28 exact overlap zero modes. This already makes the massless vectorlike overlap determinant vanish at the subtraction point. Any doublet overlap modes can only increase the nullity. The archived Weyl projectors by themselves also leave the chiral measure unspecified. Gauge gradients are zero directions of the Hessian, and the four constant link angles at \(k=0\) are separate Wilson-line coordinates. Bare plaquettes give zero on them. They are excluded by the external momentum here and can affect a charged determinant.

- **Q1.** The result is a dimensionless lattice polarization for one fixed finite Gaussian extension. The ten-term Maxwell matrix is the separate bare contribution. The archived spacelike continuum analysis uses other mass operators, continuum current vertices, three \(SU(5)\)-normalized coupling inputs and a common ultraviolet and momentum subtraction. Its one-loop coupling differences do not follow from this finite \(U(1)\) Hessian. A common chiral action, physical scale, all gauge vertices and a matching prescription, as well as the Higgs potential, still have to be derived for the original Q1. [Spacelike continuum polarization][spacelike] · [Native Dirac tower normalization and projection][tower]
- **Q2.** This Dirac Gaussian gives a vectorlike current. The overlap zero-mode obstruction and Wilson gap do not construct a chiral measure or select three families.
- **Q3.** The calculation uses gauge links and fixed fermion representations. It has no Yukawa or baryon-number-changing vertex.
- **Q4.** The metric and weak background are held fixed, so the calculation gives no gravitational propagation or vacuum-energy match. [Original four questions][four]

## Replay

Run the command in the archive's replay directory with Python 3 and python-flint 0.9.0. The script verifies SHA-256 inputs, evaluates the actual ordinate and the ten weak weights, and uses 128-bit complex-ball arithmetic for the finite matrix inversions and the two derivatives. Each of the \(16^4\) Fourier momenta is included. The two matrix sizes are 8 and 4. The replay groups internal momenta into orbits under \(p\mapsto p+k\) and keeps at most sixteen propagators of one size in memory. The JSON gives outward rational bounds with a common denominator \(10^9\). The Ward identity and the missing plaquette directions follow from the exact formulas above. The interval tests give independent checks of their numerical evaluation. The finite matrix proof and interval results are model evidence. The frozen RH result fixes critical-line location. The indexed ordinate used in the example comes from the certified zero evaluator. [Replay](ch39-five-step-wilson-current.py) · [Reference output](ch39-five-step-wilson-current.json) · [Frozen RH][rh]

~~~sh
python3 -B ch39-five-step-wilson-current.py
~~~

[two]: https://github.com/the-omega-institute/trureturing-experiments/blob/cbee7c1dca55196ca0df07180ae6517696f3058a/experiments/ch39-omega-research/replay/ch39-two-wilson-local-hypercharge.md
[five]: https://github.com/the-omega-institute/trureturing-experiments/blob/219ec8c7da4f99b476aa3054fa2078ce9e51843a/experiments/ch39-omega-research/replay/ch39-five-step-maxwell-matching.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/cbee7c1dca55196ca0df07180ae6517696f3058a/experiments/ch39-omega-research/replay/ch39-two-wilson-local-hypercharge.json
[kernel]: https://github.com/the-omega-institute/trureturing-experiments/blob/32bbb864ce6a2450e5c55b40bca3b2435d338b58/experiments/ch39-omega-research/replay/ch39-weyl-full-clock-endpoint.py
[wiring]: 五步弱联络的方环读数与零模球面分类.md
[spacelike]: https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md
[tower]: https://github.com/the-omega-institute/trureturing-experiments/blob/08fa82013dca1abc23019ead0b823d2f8099ed48/experiments/ch39-omega-research/replay/ch39-native-dirac-tower-gauge-threshold-projection.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
