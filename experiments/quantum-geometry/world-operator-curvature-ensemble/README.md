# Pure-ensemble variation of the world-operator pinching budget

Section 39.13 assigns \(B_\eta(P)=1-\operatorname{tr}(D_\eta(P)^2)\) to a pure projector \(P\), where \(D_\eta=(1-\eta)\operatorname{id}+\eta\Delta\) and \(\Delta\) erases off-diagonal entries. For \(0\le\eta\le1\) write \(g=\eta(2-\eta)\). Expansion gives \(B_\eta(P)=g(1-\sum_iP_{ii}^2)\). This experiment compares averages of \(B_\eta\) over different pure preparations of one fixed density matrix.

## Sharp interval on a rank-two support

Let \(V:\mathbb C^2\to\mathbb C^8\) be an isometry. The pure qubit inputs have unit Bloch vectors \(u\), and their eight populations after embedding have the affine form \(b+Au\). The real row vectors of \(A\) are the coefficients of \(X,Y,Z\) from the eight compressed coordinate projectors. Write \(Q=A^\mathsf{T}A\) and let its extreme eigenvalues be \(\lambda_{\min},\lambda_{\max}\). Fix a Bloch mean \(r\) with \(\|r\|<1\). Every finite ensemble with weights \(w_j\) and pure Bloch vectors \(u_j\) of mean \(r\) satisfies
\[
\sum_j w_j \|b+Au_j\|^2
  = \|b+Ar\|^2+\sum_j w_j (u_j-r)^\mathsf{T}Q(u_j-r),
\qquad
\sum_j w_j\|u_j-r\|^2=1-\|r\|^2.
\]
For a unit eigenvector \(n\), the line \(r+tn\) meets the sphere at the two real roots of \(t^2+2t(r\!\cdot\! n)+\|r\|^2-1=0\). With the convex weights that cancel the signed offsets \(t\), their covariance is \((1-\|r\|^2)nn^\mathsf{T}\). Thus two pure states suffice at each endpoint. Mixing the endpoint ensembles fills the interval. At a pure mean the interval collapses. The average budget consequently ranges over
\[
g\left[1-\|b+Ar\|^2-\lambda_{\max}(1-\|r\|^2),\
        1-\|b+Ar\|^2-\lambda_{\min}(1-\|r\|^2)\right].
\]
For \(g>0\) the width vanishes at an interior mean precisely when \(Q\) is a scalar matrix. This computation uses the quadratic geometry of convex and concave roofs on a Bloch ball. [Uhlmann, *Roofs and Convexity*](https://doi.org/10.3390/e12071799)

The complex rank-two calculation allows all pure rays in the support. The replay uses normalized Gaussian-integer seeds for two such supports. At \(r=(3/5,0,0)\) and \(\eta=1/2\), the anisotropic support gives interval \([1731/3200,75/128]\), of width \(9/200\). The isotropic control is \(Q=I_3/18\) and gives the single value \(7/12\), even though the density matrix has rank two. The two directional ensembles use \(X\) eigenstates with weights \(4/5,1/5\) and the \(Z\) chord with weights \(1/2,1/2\) respectively.

## An eight-slot remote-preparation control with real integer seeds

For a nonzero integer vector \(m\), let \(p_i=m_i^2/\sum_km_k^2\). Purify \(\operatorname{diag}(p)\) using amplitudes \(m_i/\sqrt{\sum_km_k^2}\) on \(|ii\rangle\). A computational-basis measurement on the remote register prepares coordinate states with probabilities \(p_i\). A Walsh-basis measurement prepares the sign twists of \(m\), each with probability \(1/8\). The local density matrix, with remote outputs ignored, is \(\operatorname{diag}(p)\) for either setting, including after pinching. The average branch budgets are \(0\) and \(g(1-\sum_i p_i^2)\). These are the sharp endpoints for a diagonal density matrix. Every branch budget is nonnegative, and Jensen's inequality bounds the expected squared population below by \(\sum_i p_i^2\). This applies the ensemble freedom of a fixed purification to the direct §39.13 budget. [Hughston, Jozsa and Wootters](https://doi.org/10.1016/0375-9601(93)90880-9)

If a single-copy apparatus assigns a local mean readout calibrated to the budget on each branch, its two mean absolute calibration-error bounds must sum to at least the gap. A common bound must therefore be at least half the gap. For the all-ones seed the gap is \(21/32\) at half pinching. The control with \(m=(2,1,\ldots,1)\) gives \(147/242\). A dynamical law that maps such hidden branch budgets into an immediate local gravitational mean would make that mean depend on a remote basis. The operational test requires a calibrated curvature observable, a common local initial apparatus state, all outcomes included, and spacelike separation while the remote basis and result are withheld. A coupling defined on the unconditioned density matrix has the same input in both settings. [Simon, Bužek and Gisin](https://doi.org/10.1103/PhysRevLett.87.170405)

Run **`python3 ch39-curvature-ensemble-roof.py`** from this directory. The replay independently constructs the eight-dimensional projectors, tests equality of the two full mixture matrices before and after pinching, computes the branch budgets directly from the matrix entries, and checks the directional formula against the compressed population matrix.

## Best single-copy calibration on a rank-two support

Any fixed local observable gives an affine mean on Bloch vectors \(u\). The branch target on the sphere is \(g(1-\|b+Au\|^2)\). Set \(m=(\lambda_{\min}+\lambda_{\max})/2\). Its best uniform affine approximation is
\[
M_*(u)=g(1-\|b\|^2-m)-2g(A^\mathsf{T}b)\cdot u,\qquad
E_*=\tfrac g2(\lambda_{\max}-\lambda_{\min}).
\]
The residual is \(M_*(u)-B_\eta(u)=g(u^\mathsf{T}Qu-m)\). To see the lower bound for all affine fits, prepare the two antipodal eigenstates at each extreme eigenvalue with equal weights. Both ensemble means are zero, so the two fitted means coincide. The average target values differ by \(2E_*\). Their mean errors require worst-case error at least \(E_*\).

The optimum is unique. After subtracting the affine part of the target and scaling out \(g>0\), the problem is to fit \(q(u)=u^\mathsf{T}Qu\). The two extremal pairs fix the intercept at \(m\) and force the remaining linear functional \(L\) to vanish on any unit extreme direction \(n\). For a unit \(v\perp n\) and \(0<t\le1\), average the two perturbed directions \(\pm\sqrt{1-t^2}\,n+tv\). The cross terms cancel. Using the corresponding error bound at an extreme, and repeating with \(-v\), yields \(|L(v)|\le t(\lambda_{\max}-\lambda_{\min})\). Sending \(t\) to zero fixes all tangent directions. At \(g=0\), an exact fit vanishes on the entire unit sphere and so is the zero affine function.

### When the optimum is a probability

For an isometric embedding into \(d\) slots, each compressed slot effect has rank at most one, so \(\operatorname{tr}Q=\|b\|^2\). At antipodal unit vectors \(u,-u\), put \(p=b+Au\), \(s=b-Au\), and \(\lambda=\|Au\|^2=\|p-s\|^2/4\). Both vectors are probability distributions and \(p_i+s_i\le1\), the diagonal of the projection onto the two-dimensional support. Then \(M_*(u)/g=1-\|p\|^2+\lambda-m\) for \(g>0\). The spectral bounds give \(\lambda/2\le m\le(\lambda+p\!\cdot\!s)/2\), because \(\lambda+p\!\cdot\!s=\operatorname{tr}Q\). Also \(p\!\cdot\!s+\|p\|^2\le1\). These inequalities give the lower probability bound.

For the upper bound, let \(k=\min p_i\). The remaining \(d-1\) entries have sum \(1-k\), so \((d-1)\|p\|^2\ge(1-k)^2\ge1-2k\). Since \(p\!\cdot\!s\ge k\) and \(\|s\|^2\le1\), we have \(4\lambda\le d\|p\|^2\). It follows that \(\lambda-m\le \lambda/2\le\|p\|^2\) for \(d\le8\). Thus the minimax observable on the two-dimensional support has spectrum in \([0,g]\). At \(g=0\) its two eigenvalues are zero. In the boundary family, one basis state occupies a single slot and the other is uniform on the remaining \(d-1\) slots. Its larger fitted eigenvalue at full pinching is \(1\) at \(d=8\) and \(65/64\) at \(d=9\).

### A nonconstant single-copy response

Use the eight rows \((3,0),(0,1),(0,2),(0,2),(1,1),(1,-1),(1,i),(1,-i)\), scaled by \(1/\sqrt{13}\). Then \(Q=\operatorname{diag}(4,4,57)/338\). The effect restricted to the support is \(g(485I-96Z)/676\). A coordinate measurement followed by a binary output with probabilities \((233/468,425/468,425/468,425/468,3/4,3/4,3/4,3/4)\) times \(g\) realizes the same mean even after pinching. The replay checks all three antipodal ensembles by comparing their full matrices before and after pinching. At half pinching the worst bias is \(159/2704\), and the mean changes by \(36/169\) between local \(-Z\) and \(+Z\) preparations. The hidden choice among antipodal ensembles gives the same mean \(1455/2704\).

A retarded curvature model with linear response to this source mean would predict a local polarization contrast \(36/169\) times the independently calibrated response to a unit change in source mean, and zero contrast when only an unreceived remote ensemble label changes. These two preparation controls require the same local apparatus state and the same response kernel. The result fixes the scalar source calibration and its irreducible fit error. The gravitational response kernel and its coupling must come from a dynamical model or a separate measurement. [Simon, Bužek and Gisin](https://doi.org/10.1103/PhysRevLett.87.170405)

## Optimal binary calibration on two independent copies

For an arbitrary density matrix \(\rho\) in \(d\ge2\) slots, compare its purity before and after partial pinching. The loss is
\[
C(\rho)=\operatorname{tr}(\rho^2)-\operatorname{tr}(D_\eta(\rho)^2)
=g\sum_{i\ne j}|\rho_{ij}|^2,
\qquad g=\eta(2-\eta).
\]
For an input \(\rho\otimes\rho\), the signed observable \(g(F-P_{\mathrm{same}})\) has exact mean \(C(\rho)\). Here \(F\) swaps the two copies and \(P_{\mathrm{same}}\) projects onto the same-coordinate vectors \(|ii\rangle\). Its eigenvalues are \(0\) on those vectors, \(+g\) on the symmetric off-diagonal pairs, and \(-g\) on the antisymmetric pairs.

For a binary output, use \(E=(2g/3)P_+\), where \(P_+\) projects onto the symmetric off-diagonal pairs. Write \(a=\sum_{i\ne j}\rho_{ii}\rho_{jj}\) and \(b=\sum_{i\ne j}|\rho_{ij}|^2\). Its click probability is \(g(a+b)/3\). Positivity of each principal two-dimensional block gives \(0\le b\le a\), and \(\sum_i\rho_{ii}^2\ge1/d\) gives \(a\le1-1/d\). The absolute bias is \((g/3)|a-2b|\le g(1-1/d)/3\). A flat pure state and the maximally mixed state attain the two bias signs.

For the converse, average the iid inputs of flat pure states whose coordinate phases independently take uniform third roots of unity. In the two-copy density matrix each coordinate phase exponent belongs to \(\{-2,-1,0,1,2\}\), so averaging keeps exactly the entries with matching unordered coordinate pairs. The averaged input is \(T=(P_{\mathrm{same}}+2P_+)/d^2\), and \(2I/d^2-T=(P_{\mathrm{same}}+2P_-)/d^2\) is positive, where \(P_-\) projects onto the antisymmetric off-diagonal pairs. The maximally mixed state has target zero, so any binary effect of uniform error \(e\) clicks on \(I/d^2\) with probability at most \(e\). Each twirled pure state has target \(g(1-1/d)\), so its average click probability is at least \(g(1-1/d)-e\). Positivity of the effect and the operator bound on \(T\) place that average at most \(2e\), proving the matching lower bound.

The replay checks the complete twirled matrix, the signed and binary expectations on pure and mixed inputs, and the eight-slot coordinate and Walsh controls above at \(\eta=1/2\). Two independent draws give the same \(I/d^2\) joint matrix for either ensemble. They give binary probability \(7/32\) and signed mean zero. If both copies share one pure branch, the coordinate ensemble gives zero for both outputs and the Walsh ensemble gives binary probability \(7/16\) and signed mean \(21/32\). The shared-label protocol uses joint inputs \(\sum_s w_s P_s\otimes P_s\); the minimax statement concerns \(\rho\otimes\rho\).

Run **`python3 ch39-two-copy-purity.py`** from this directory.

## Detecting a shared phase label with local readouts

Prepare two flat pure states with coordinate phases drawn from third roots of unity. Sharing one phase vector gives \(T=(I+F-Q)/d^2\), where \(F\) is the swap and \(Q=\sum_i|ii\rangle\langle ii|\). Drawing the two phase vectors independently gives \(U=I/d^2\). Both joint inputs have single-copy marginals \(I/d\), and both have joint coordinate probabilities \(1/d^2\). This comparison uses flat phase draws in both preparations.

The difference \(T-U=(F-Q)/d^2\) is \(+1/d^2\) on the symmetric off-diagonal pairs, \(-1/d^2\) on the antisymmetric off-diagonal pairs, and zero on the same-coordinate subspace. The largest absolute binary click gap is therefore \((d-1)/(2d)\), achieved by the symmetric off-diagonal projector. For effects whose two outcomes have positive partial transpose, one may instead test \((T-U)^\Gamma=(|\Omega\rangle\langle\Omega|-Q)/d^2\), where \(\Omega=\sum_i|ii\rangle\). Its positive spectral contribution is \((d-1)/d^2\) on the ray of \(\Omega\), and its negative part has the same trace. The transformed effect lies between zero and identity, so the absolute click gap is at most \((d-1)/d^2\). This also bounds measurements by local operations and classical communication. [Matthews, Wehner and Winter](https://arxiv.org/abs/0810.2327)

In eight slots, measure both copies in the same real Walsh basis and compare the output labels. The equal-label effect \(M=\sum_s |w_sw_s\rangle\langle w_sw_s|\) is invariant under partial transpose. Its expectation on \(\Omega\) is \(8\), and \(\operatorname{tr}(MQ)=1\) because the Walsh vectors have flat coordinate magnitudes. This local measurement with comparison attains the positive-partial-transpose bound. The replay calculates the probabilities as exact rational matrix contractions.

| Click rule | Shared phase vector | Independent vectors | Gap |
| --- | ---: | ---: | ---: |
| Joint symmetric off-diagonal projection | \(7/8\) | \(7/16\) | \(7/16\) |
| Equal outputs in the local Walsh bases | \(15/64\) | \(1/8\) | \(7/64\) |
| Equal outputs in the coordinate bases | \(1/8\) | \(1/8\) | \(0\) |
| One fixed Walsh outcome on a single copy | \(1/8\) | \(1/8\) | \(0\) |

In a retarded source fixture, gather the measurement record at the actuator before launching the compact conserved stress. Use its click bit to select either zero stress or the unit compact potential delayed by four time units, with the same normalization and unit gain in all four readouts. The delayed source lies in the future cone of the actuator record. The continuum reference enclosure at \(R=40\) and source-relative phase \(-5/16\) gives a positive unit response between \(265\) and \(273\) in the normalized tide \(R\delta R_{0203}/(4G)\). Multiplying by the click gaps gives a joint mean contrast between \(117\) and \(119\), a local Walsh mean contrast between \(29\) and \(30\), and zero for both controls. The assigned stress response is part of the model. [Finite-distance reference calibration](../compact-ward-density/README.md#three-tidal-samples-with-unknown-common-detector-gain)

Run **`python3 ch39-shared-phase-local-readout.py`** from this directory.

## Source variance with a fixed unread channel

At eight slots and half pinching, an optimal marker record explains \(3/5\) of a single Walsh contrast variance. Two independent Walsh contrasts measured from one shared record have a sharp combined bound of \(7/6\), attained by a blockwise Hadamard measurement. The same pinching channel also admits an uninformative record. [Proof and independent replay](pinching-stress-variance.md)

[Shared-record detector mixing](shared-detector-mixing.md) proves the unique covariance at maximal shared variance and gives tests using two independently calibrated response directions.

[Exact symmetric tilted-detector bound](tilted-walsh-support.md) gives the optimal common-record variance, an attaining measurement, and its near-parallel limit.

[Arbitrary near-parallel detector bisectors](arbitrary-walsh-bisector.md) gives the leading deficit for every orientation and a finite-angle estimate that accounts for spectral degeneracies.
