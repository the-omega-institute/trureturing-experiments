# Can the prime-19 site-return bias close the cubic bridge gauge gap?

Positive averaging over actual zeta-zero heights leaves a projected inverse-coupling gap **greater than \(4.393276315\)** in the fixed cubic bridge with physical split magnetic masses and coupled light running. The bound holds for quenched stiffness and for zero-field annealed stiffness when each fixed-height background is scalar for the external gauge probe. The sinc window through height 2048 gives a site-return bias in \([-0.013932934078746,-0.013932934078745]\). Its sign belongs to the neutral observable. The averaging measure is positive. The evidence is a written derivation with exact rational checks and directed Arb intervals. [Arithmetic window][window] · [Common charged origin][charged] · [Replay](replay.py) · [Certificate](certificate.json)

## Physical split threshold and coupled running

Keep the preselected three-copy cubic benchmark. At each height use the original benchmark scale, high-side coupling and one-loop boson matching, with the scalar, vector and finite terms fixed by that benchmark. Replace its heavy fermion spectrum by the magnetic prescription under test. Keep the nineteen sites, unit edge weights and Berry links on zero-clock edges. On the clock edges retain their phases at that height. For each physical charge use a rank-three isometric compression of its Hermitian magnetic Laplacian \(H_q(\gamma)\). The three positive Dirac masses are the square roots of the compressed eigenvalues times one common physical mass unit. The bound covers every isometric choice, even when the chosen subspace varies with height. The split comparison keeps the same representations and pairings and allows the two blocks originally sharing a locking mass to have distinct mass triples. [Locking pairings and magnetic prescription][bridge]

The fundamental \(6Y_{\rm SM}\) weights are \((-2,-2,-2,3,3)\). On \(\wedge^2 5\) they add pairwise. The two Weyl fields in a Dirac pair use conjugate representations and have equal indices. Let \(m_X,m_C,m_E\) be the respective geometric means over the three Dirac copies, with each copy counted once per representation. The dimensions already enter the indices. In GUT normalization \(I_1=(3/5)\dim(R)Y_{\rm SM}^2\). The fundamental index is \(1/2\) for either nonabelian factor, with the multiplicity of the other factor included.

| Block | \(SU(3)\times SU(2)\) and \(Y_{\rm SM}\) | \(6Y_{\rm SM}\) | \((I_1,I_2,I_3)\) | \(L\cdot I\) |
| --- | --- | ---: | --- | ---: |
| \(X\), color–color | \((\bar 3,1)_{-2/3}\) | \(-4\) | \((4/5,0,1/2)\) | 201 |
| \(C\), color–weak | \((3,2)_{1/6}\) | \(+1\) | \((1/10,3/2,1)\) | \(-270\) |
| \(E\), weak–weak | \((1,1)_1\) | \(+6\) | \((3/5,0,0)\) | 69 |

With \(A_i=\alpha_i^{-1}=4\pi/g_i^2\), set \(L=(115,-333,218)\) and \(J=L\cdot A/201\). The one-loop SM vector \(b=(41/10,-19/6,-7)\) and the common inverse coupling both have zero \(L\)-projection. In the low-side matching equation for \(2\pi A\), the Dirac factor \(4/3\) times three copies gives a term \(4\sum_{B=X,C,E} I_B\log(v/m_B)\). The entries in the last column sum to zero. Its contribution to \(J\) is therefore
\[
 J_{\rm heavy}=-\frac{2}{\pi}\log R_{\rm eff},
 \qquad R_{\rm eff}=\frac{m_X\,m_E^{23/67}}{m_C^{90/67}}.
\]
This eliminates the one-loop running logarithm even though the other coupling-difference equation changes when \(C,E\) split. In particular, \((5,3,-8)\) on the fermion term in units of \(2\pi A\) gives \(12\log(m_C/m_E)\). The test evaluates the projection in the original matching window. [One-loop projection and spectral comparisons][bridge]

Write \(K_q\) for the Laplacian on the 123 zero-clock edges and \(D_{\rm clk}\) for the clock-edge degree diagonal. Each clock-edge energy satisfies \(0\le |x_i-U_{ij}x_j|^2\le2(|x_i|^2+|x_j|^2)\) for unitary \(U_{ij}\). Thus \(K_q\preceq H_q(\gamma)\preceq K_q+2D_{\rm clk}\) for all phases, including unitary multiplicity factors. Exact Schur pivots give \(\lambda_{\max}(H_{-4})<23.32\), \(\lambda_{\min}(H_{+1})>1.109\), and \(\lambda_{\max}(H_{+6})<23.40\). For \(+1\), the pinned rational calculation allows a diagonal error budget for the individually approximated unit edge phases. Rayleigh bounds survive isometric compression. The three geometric means therefore obey the uniform bound
\[
 R_{\rm eff}<B_{\rm split}
 =23.32^{1/2}\,23.40^{23/134}\,1.109^{-45/67}
 \in(7.739288405,7.739288406).
\]
The common mass unit cancels. Using the same bound for every background leaves its phases and mass prescription in place. [Exact spectral replay][bridge-code]

Let \(R_\star=1/E_3(u)\) denote the original one-loop cubic benchmark ratio, with the pinned \(u=1-[2(\gamma^2+1/4)]^{-1}\) at each actual height. Monotonicity of the rational cubic response on \([0,1]\) gives \(21698.4758<R_\star<21698.4838\). The replay also evaluates the original one-loop matching prescription on that full \(u\) interval to verify the matching-scale window \(v\in[7.59,7.63]\times10^{14}\,\mathrm{GeV}\). These are benchmark inputs and consequences of the preselected prescription. [Cubic response][cubic] · [High-side matching formula][match]

The coupled light evolution uses the specified three-generation, one-doublet \(\overline{\rm MS}\) SM with two-loop gauge and one-loop Yukawa beta functions, including \(t,b,\tau\) Yukawa feedback and the fixed \(1\,\mathrm{TeV}\) inputs. Put \(x_i=g_i^{-2}\), \(q_i=1/x_i\), \(h_f=y_f^2\) and \(t=\log(\mu/(1\,\mathrm{TeV}))\). Its equations are
\[
 \dot x=-b/(8\pi^2)+(-Bq+Dh)/(128\pi^4),\qquad
 \dot h_f=h_f[(Ch)_f-(Gq)_f]/(8\pi^2),
\]
with the coefficient matrices of the pinned light flow. The directed first-exit and Taylor integration gives the change
\(\Delta J=4\pi L\cdot(x-x^{(1)})/201\) relative to the one-loop reference \(x^{(1)}\). It is increasing throughout the window and lies in \((0.66057874,0.66064915)\). The upward-running sign is positive. Inserting it in the low-side prediction contributes \(-\Delta J\) relative to the one-loop prediction. The coupled result includes the gauge and Yukawa terms once. [ODE, coefficients and interval integrator][light]

Subtract the common measured \(J\) at \(1\,\mathrm{TeV}\) from that low-side prediction with the trial fermion masses. Its excess is
\[
 D_\gamma=\frac{2}{\pi}\log(R_\star/R_{\rm eff})-\Delta J.
\]
Define \(d_*\) by substituting the lower endpoint of the full cubic target range \(1/E_3(1)\), the spectral cap \(B_{\rm split}\), and the integrated \(\Delta J\) at the upper matching scale. The certificate encloses \(d_*\) in \((4.393276315,4.393276316)\). Every background has \(D_\gamma>d_*\). Matching would require an additional **negative** projected term of magnitude \(D_\gamma\). The old \(3.61752\) floor used the \(q=+2\) spectral proxy for the common unsplit \(Y\) masses while retaining the bridge indices. Charge \(+2\) belongs to the light \(\bar 5\) antitriplet and supplies no physical mass charge here. [Unsplit light-flow benchmark][light] · [Physical representations][bridge]

## Zero-field Hessians and the fixed-height symmetry

Use common Euclidean sources \(F\) at the low-side reference and normalize a unit stiffness probe in each gauge group to have Hessian coefficient \(A_i\). For an isotropic Hessian one can select any unit generator and two-form direction in each group. When averaging orientations, use the corresponding normalized component traces for the measured \(A_i\). Write \(\mathcal P(K)=(115K_1-333K_2+218K_3)/201\) for this linear projection. The assumption connecting the matching calculation to a partition is that its fixed-height, renormalized low-side Hessian \(K_\gamma\) satisfies \(\mathcal P(K_\gamma)-J_{\rm data}=D_\gamma\) in those common source conventions. The light flow is applied in each fixed-height matching before this comparison.

For real \(C^2\) actions \(\Gamma_\gamma\) with a positive source-independent prior \(\nu\), assume \(0<Z(0)=\int e^{-\Gamma_\gamma(0)}\,d\nu(\gamma)<\infty\). The following calculation is immediate on finite support. For an infinite law assume a neighborhood on which differentiation twice under the integral is valid, for example by integrable majorants for the integrands and their first two derivatives. Put
\[
 d\pi_F(\gamma)=Z(F)^{-1}e^{-\Gamma_\gamma(F)}\,d\nu(\gamma).
\]
Differentiating the exponential gives \(\nabla\Gamma_{\rm eff}=\mathbb E_{\pi_F}\nabla\Gamma_\gamma\) and
\[
 \nabla^2\Gamma_{\rm eff}(0)
  =\mathbb E_{\pi_0} K_\gamma-\operatorname{Cov}_{\pi_0}(g_\gamma),
 \qquad g_\gamma=\nabla\Gamma_\gamma(0).
\]
Here the covariance is \(\mathbb E(gg^\mathsf T)-\mathbb E(g)\mathbb E(g)^\mathsf T\). The exponential reweights the prior at zero source. With \(g_\gamma=0\) at each height, \(\mathcal P(\nabla^2\Gamma_{\rm eff})-J_{\rm data}=\mathbb E_{\pi_0}D_\gamma>d_*\). It would also suffice for \(g_\gamma\) to be the same for every background. For the quenched action \(\int\Gamma_\gamma(F)d\nu\) with \(\nu\) normalized, differentiation gives the prior mean Hessian directly, so the same bound holds even with fluctuating tadpoles. In either case one normalized law must be used for all three coefficients.

A genuinely scalar fixed-height background in the continuum matching has no such tensor tadpole. If its conditional action obeys \(\Gamma_\gamma(RF)=\Gamma_\gamma(F)\) for all external proper Euclidean rotations, its first derivative is an invariant two-form. There are no \(SO(4)\)-invariant two-forms. For example, each component \(F_{\mu\nu}\) changes sign under a rotation by \(\pi\) in a coordinate plane containing \(\mu\) and a different index from \(\nu\). Full spatial rotations also suffice when a Euclidean time direction is present, since the electric and magnetic components each transform as a three-vector. The unbroken gauge symmetry separately forbids a single adjoint insertion for color and weak isospin. In a traced scalar mass block this includes \(\operatorname{tr}_R T^a=0\). The spin trace of a single Pauli curvature insertion vanishes for a spin-independent scalar mass and a complete spin trace. For hypercharge the generator is a scalar in each block and its trace can be nonzero. Cancellation of the unweighted hypercharge trace in a complete \(10\) cannot be used with different spectral functions for the split blocks. The absence of an external two-form at fixed height is sufficient for the Abelian coefficient as well.

The pinned matching uses the shell spectrum as internal scalar masses and the light EFT on a rotation-invariant external background. At this level scalar gauge coefficients can be represented with \(g_\gamma=0\) separately at every height. The pins do not define the dependence of an exact microscopic partition on \(F\). If the shell orientation, flux, or a spin-polarized preparation couples as an external tensor, the symmetry can instead relate two conditional actions with different backgrounds. A group symmetry of the ensemble yields an invariant mean gradient, possibly zero, and permits a nonzero invariant covariance. A fixed discrete group suffices only if its representation on the probed two-forms has no fixed vector. A threefold spatial rotation, for instance, permits an axial component. In the usual Abelian convention CP flips the magnetic field and leaves the electric field even. It can also conjugate clock and Berry data. CP of the joint construction alone does not force all gradients at each height to vanish. A prior over positive heights alone does not supply a separate conjugate Berry background.

The actual shell gives a check on what a full trace can enforce. At fixed \(\gamma\) take the raw unit-charge Hermitian adjacency matrix \(A(\gamma;f)\) with the native Berry and clock phases. Add a small angle \(f\) to the ascending chord-724 links and \(-f\) to their reverses. A triangle with ordered unit holonomy \(U_T\) and net 724 traversal count \(a_T\) contributes \(6\Re(e^{ia_T f}U_T)\) to the full \(\operatorname{Tr}A^3\), including both orientations and all three starting sites. The derivative \(-6\sum_T a_T\Im U_T\) is in \((79.463699399,79.463699400)\) and \((-123.474665595,-123.474665594)\) at the first and second actual heights, respectively. The exact edge labels are invariant under cyclic coordinate permutation, including this choice of graph source. Under a coordinate swap the Berry phases conjugate and the clock traversal labels stay fixed. Consequently the swap sends \(A(\gamma;f)\) to \(\overline{A(-\gamma;-f)}\). The triangle \((0,7,2,0)\) has clock traversal \((1,-1)\). Its holonomies at opposite heights differ at both sampled actual zeros, as certified by \(2|\sin(\gamma(	heta_{724}-	heta_{804}))|>0\). A change of site gauge preserves that loop holonomy. The derivative measures the response of oriented graph holonomy. Identifying it with an external hypercharge field-strength tadpole would require a sourced microscopic action and a conversion of units. [Native Berry links and clock angles][raw] · [Directed intervals](certificate.json)

## Size and sign of an evasion

Let \(C_i\) be the variances of the normalized gradients in the three chosen directions, or the corresponding mean diagonal variances if the measurement uses component traces. They are nonnegative for real actions and positive weights. A covariance could close the projected gap only if
\[
 \mathcal P(C)=\frac{115C_1-333C_2+218C_3}{201}
 =\mathbb E_{\pi_0} D_\gamma>d_*.
\]
The minus sign on the weak contribution means that weak variance alone increases the gap. If the backgrounds preserve the unbroken nonabelian gauge groups and only an Abelian tensor gradient fluctuates, the bound requires \(C_1>7.678682950\) in the stated source normalization. Its standard deviation must exceed \(2.771043657\). At two heights with posterior masses \(p,1-p\) and a single normalized hypercharge gradient \(g_1,g_2\), the variance is \(p(1-p)(g_1-g_2)^2\). Even at equal weights the separation must exceed \(5.542087314\). When an isotropic trace over six two-form components is used, the total squared centered gradient averaged over backgrounds is six times the mean component variance. These are necessary magnitudes for this projection, with matching in the other direction still an independent condition.

For a positive illustrative orientation pair, assign two equally weighted backgrounds with the same local stiffness and opposite linear terms \(\pm a f\) in a hypercharge direction. Then the orientation-dependent term in the ensemble action is \(-\log\cosh(a f)\). It is even and changes the stiffness by \(-a^2\) in that direction. Taking \(a^2=(201/115)\mathbb E_{\pi_0}D_\gamma\) realizes the required correction in this projection. A rotationally invariant version in a tensor probe averages a fixed oriented hypercharge two-form and its conjugate over all proper rotations. Its covariance has trace equal to the squared two-form norm, giving a mean component variance equal to that norm squared divided by six. These examples use additional first-order couplings. The directed bounds give the required size and supply no physical value for those couplings.

For positive source-dependent weights \(w_\gamma(F)\) multiplying a fixed measure, put \(\ell_\gamma=\nabla\log w_\gamma(0)\) and \(M_\gamma=\nabla^2\log w_\gamma(0)\). The new Hessian is
\[
 \mathbb E_{\pi_0} K_\gamma-\mathbb E_{\pi_0} M_\gamma
   -\operatorname{Cov}_{\pi_0}(g_\gamma-\ell_\gamma).
\]
The two subtracted terms together must project to \(\mathbb E_{\pi_0}D_\gamma\) to close this gap. If \(w_\gamma(F)d\nu\) is normalized at each source by dividing by \(\int w_\gamma(F)d\nu\), add \(\nabla^2\log\int w_\gamma(F)d\nu\) to the formula. This term is the prior mean of \(M_\gamma\) plus the prior covariance of \(\ell_\gamma\) at zero source. A common factor in the weights cancels in a normalized law. For instance, in a two-height law with unequal vacuum actions, multiplying the first weight by \(e^{r f^2/2}\) changes the normalized-prior annealed Hessian by \(-r(\pi_0(1)-\nu_0(1))\) along the chosen direction. The mean curvature can then move even when both fixed-height gradients vanish. Source dependence would need a physical derivation from the common action.

A finite Hermitian Euclidean Gibbs trace with real sources and a convergent trace provides positive \(Z_\gamma\). A paired massive vectorlike Euclidean determinant with anti-Hermitian massless operator and positive real mass also gives positive factors \(m^2+\lambda^2\) and positive factors for zero modes. Either can furnish a real logarithm in its own setting. If a proposed microscopic measure instead has complex phases, the same derivative identity can be used on a local branch when \(Z(0)\ne 0\), with algebraic complex moments and no positive probability or semidefinite covariance. A real Euclidean measure on the benchmark is a stated premise. A full chiral gauge partition would require a sourced measure and a treatment of phases, and a Lorentzian amplitude is a different object.

Finite-source measurements can distinguish annealed and quenched response even with zero tadpoles. Along one direction with exactly \(\Gamma_\gamma(f)-\Gamma_\gamma(0)=\kappa_\gamma f^2/2\), the annealed action difference begins at
\[
 \tfrac12\mathbb E_{\pi_0}\kappa\,f^2
   -\tfrac18\operatorname{Var}_{\pi_0}(\kappa)\,f^4+O(f^6)
\]
when the required moments exist, for example on finite support. Its second derivative at nonzero \(f\) is \(\mathbb E_{\pi_f}\kappa-f^2\operatorname{Var}_{\pi_f}(\kappa)\). Distinct finite-field probes of the three gauge groups can induce different posteriors. The bound concerns the shared zero-source Hessian projection.

## The finite actual-zero check

At a fixed height, for the Hermitian charged hopping matrix \(A\), the population second derivative gives the conductance Laplacian \(L_{\rm site}=\tfrac12 D^*\operatorname{ad}_A^2D\), where \(D\) embeds site populations as diagonal matrices. On each hop \(|A_{ij}|^2=1\). Clamp the pole after recovering \(L_{\rm site}\). The nineteen-site graph has a universal pole and the prepared site \(s=(13,13,23)\) also links to every other site. Thus the interior grounded matrix \(B\) has \(B\mathbf 1=\mathbf 1\) and \(Be_s=19e_s-\mathbf 1\). The site spectral weights are \(1/18\) and \(17/18\) at \(1\) and \(19\). Its coherent return at the same height is
\[
 P_s(\gamma)=145/162+(17/162)\cos(\gamma\log19).
\]
Phase shifts of unit hops leave these conductances alone. The shared charged origin supplies the graph and clock for the neutral return. A field derivative of the gauge free energy requires separate source couplings. [Charged populations and grounding][charged]

Take \(W(t)=\operatorname{sinc}^4((t-1024)/128)+\operatorname{sinc}^4((t+1024)/128)\), with \(\operatorname{sinc}(x)=\sin(x)/x\), and \(\nu(\gamma_j)\propto W(\gamma_j)\) through \(T=2048\). The replay isolates 1,562 ordered critical-line boxes, checks the total nontrivial positive zero count \(1,561\) through the cutoff and checks that the last included and first excluded boxes straddle it. Every included weight is positive. The mean of \(\cos(\gamma\log19)\) is in \([-0.132772665926869,-0.132772665926868]\). The mean site return is in \([0.881128794316316,0.881128794316317]\). The pinned explicit-formula calculation isolates the negative prime-19 term and bounds the truncation. The two individual witnesses are \(\gamma_1\in(14.134725141734,14.134725141735)\) and \(\gamma_2\in(21.022039638771,21.022039638772)\). The finite count and return checks use no information on critical-line status above the isolated prefix. [Prime isolation and tail bound][window] · [Finite certificate](certificate.json)

With these weights the quenched projected gap still exceeds \(d_*\). The annealed projected gap does too in the fixed-scalar case for any finite, real vacuum actions \(\Gamma_\gamma(0)\), since the resulting posterior is positive and normalized. The measured return is the average under \(W\). A distinct posterior generally gives a different return mean. A common positive, source-independent reweighting by any function of the measured return would also preserve the stiffness bound.

## Replay and scope

From the experiments repository root, using Python 3.12.13, python-flint 0.9.0 (FLINT 3.6.0), NumPy and SymPy 1.14.0, run the following. The replay reads its inputs by full Git commit ID. A full clone containing the research branch has the requisite objects. It recomputes the physical spectral enclosures, matching-window bound, light displacement, actual-zero sums and oriented trace checks. The proof supplies the partition differentiation and symmetry argument. The certificate records conservative integer endpoints and their scales.

~~~sh
proof=experiments/ch39-omega-research/standalone/ch39-prime19-annealed-gauge
python3 -B "$proof/replay.py" --repo . | diff - "$proof/certificate.json"
~~~

The result excludes one mechanism for the gauge part of Q1. A common microscopic action still needs to derive the charged mass hierarchy and unit, the dynamics of the zero law and preparation, the sourced symmetries or any nonzero tadpoles, the heavy and mixed higher-loop decoupling terms, and Higgs and electroweak matching. Q2 remains open for the interacting four-dimensional chiral operator and unique three-family selection. Q3 remains open for the Yukawa, mixing, neutrino and baryon-violation dynamics. Q4 remains open for Lorentzian helicity two, the gravitational normalization and the positive vacuum scale. All four original questions still require simultaneous derivation from the same action. [Original questions][questions]

[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[charged]: https://github.com/the-omega-institute/trureturing-experiments/blob/a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e/experiments/ch39-omega-research/standalone/ch39-charged-origin-of-prime-readout/README.md
[bridge]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[bridge-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.py
[light]: https://github.com/the-omega-institute/trureturing-experiments/blob/987b6b67a8148502f80564f6b235b60e1e407d8a/experiments/ch39-omega-research/replay/ch39-cubic-bridge-coupled-light-flow.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py
[match]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[raw]: https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
