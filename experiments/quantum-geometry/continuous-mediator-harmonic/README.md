# A separated harmonic gauge for the Hilbert continuum of mediators

The frozen continuum physical symbol has two metric tensor modes and a positive-energy non-tensor spectrum bounded uniformly below the metric speed. Place two distinct auxiliary harmonic speeds in the gap. The full gauge-fixed companion then has a smooth positive symmetrizer and the metric timelike covector cone. The argument handles the continuous part of the spectrum through spectral projections and a subsidiary-wave identity. [Continuum physical energy](https://github.com/the-omega-institute/trureturing-experiments/pull/1713) · [Finite metric-cone gauge](https://github.com/the-omega-institute/trureturing-experiments/pull/1709) · [Research issue #1716](https://github.com/the-omega-institute/trureturing-experiments/issues/1716)

## The bounded full companion

Use the sigma-finite species measure, uniform bare speed bounds and small background \(x\in L^2(\mu;\mathbb R^3)\) from the continuum physical calculation. Work in a frozen æther frame. After the unit and orthogonality constraints are eliminated, the field space is
\[
\mathcal F=\mathbb C^{13}\oplus L^2(\mu;\mathbb C^3).
\]
Use the natural Hilbert pairing to represent the field equation space. The principal symbol \(P_x(\xi)\) is bounded and self-adjoint for real covectors. Its dependence on the background is norm smooth locally. The species block acting on mediator variations uses only bounded multiplication by the speed coefficients. Each coupling from a finite field slot into the species space uses the \(L^2\) profile \(x\), its adjoint integrates against \(x\), and every quadratic coefficient in the finite field block uses an integral of two profile components. These terms follow by differentiating the projected first-derivative expressions in the reduced action. They also follow by approximation by simple profiles and bounded simple speeds, taking the finite calculation on the corresponding cell modes and retaining the decoupled multiplication components.

The principal diffeomorphism map \(R_x(\xi):\mathbb C^4\to\mathcal F\) is injective at nonzero covectors, by its metric components. The Noether identities are
\[
P_x R_x=0,\qquad R_x^\dagger P_x=0.
\]
They extend from simple profiles by norm continuity. For the same harmonic condition \(C\) and gauge addition \(A\) as in the finite calculation,
\[
CR_x=\tilde q I,\qquad R_x^\dagger A=\hat q\,g^\flat ,
\]
where \(g^\flat\) gives the nonsingular metric pairing on the gauge components. These two contractions involve only the metric components of \(R_x\).

Normalize the spatial covector \(n\) to unit length and use the speed convention \(D_t=-i\partial_t\). Choose the auxiliary speeds strictly between the non-tensor continuum bound and the metric speed in order, \(s_*<\tilde c<\hat c<1\). The pure temporal block of \(P_x+AC\) is invertible at the vacuum, from the finite temporal block and the identity kinetic coefficient on the species fields. The block remains invertible by norm continuity for sufficiently small \(\|x\|_2\). Construct the bounded companion \(T_x(n)\) on \(\mathcal F\oplus\mathcal F\) in the variables \((U,D_t U)\).

At the vacuum the full companion is the finite gauge-fixed symbol plus the uncoupled continuum multiplication companion. Its spectrum consists of the non-tensor physical cluster, the two metric roots, and the four auxiliary roots. These parts have positive mutual separation, except for any crossings within the non-tensor cluster. Their Riesz projections, obtained by resolvent integration on fixed disjoint contours, persist for small \(\|x\|_2\). To see that the contours exhaust the spectrum, bound \(T_x\) and use the vacuum resolvent on the compact complement of the chosen neighborhoods inside that bound. At small \(\|x\|_2\), the inverse there persists by a Neumann series. The argument is uniform in the unit sphere of directions. Each auxiliary projection has rank four by norm continuity from the vacuum.

## The auxiliary clusters have no generalized polarizations

At a \(\tilde q=0\) root, \(R_x\chi\) gives four independent pure gauge amplitudes, and hence four companion eigenvectors. This exhausts the rank-four Riesz subspace. At a \(\hat q=0\) root, let \(\Pi_x\) be the orthogonal projection onto \(\operatorname{im}R_x\). The projection is smooth, from \(R_x(R_x^\dagger R_x)^{-1}R_x^\dagger\). At the vacuum \(P_0+\Pi_0\) is invertible there. Its finite quotient has no physical root at the auxiliary speed, and the infinite species block is a multiplication pencil uniformly bounded away from zero. Thus \(P_x+\Pi_x\) remains invertible in operator norm. Since \(P_xR_x=0\) and \(P_x\) is self-adjoint, the equation \(P_x v_0=-Ab\) has a solution orthogonal to the gauge image for every \(b\in\mathbb C^4\). Here \(Ab\) is orthogonal to the gauge image by the \(\hat q=0\) identity.

Adding \(R_x(b-Cv_0)/\tilde q\) produces a solution \(v\) of \((P_x+AC)v=0\) with \(Cv=b\). These four eigenvectors exhaust the other rank-four Riesz subspace. In each case the companion acts as a scalar on the corresponding auxiliary subspace, so the ambient Hilbert norm restricts to a positive symmetrizer there.

## The physical cluster and its energy

Let \(E_x\) be the sum of the non-tensor and two tensor Riesz projections. For a state in the full phase space, compute the gauge-condition state \((H,D_tH)\) from \(H=C(D_t,n)U\), using the leading temporal block to evaluate \(D_t^2U\). This gives a bounded map \(B_x\) into the eight-dimensional auxiliary wave phase. Applying the Noether contraction to the constant-coefficient gauge-fixed differential equations gives \(\hat q(D_t,n)H=0\). If \(T_{\hat g}\) denotes its wave companion, the resulting exact relation is
\[
 B_xT_x=T_{\hat g}B_x .
\]
For \(z\) on the physical contours it follows that \(B_x(z-T_x)^{-1}=(z-T_{\hat g})^{-1}B_x\). Integration along those contours gives \(B_xE_x=0\), since they enclose neither branch of \(T_{\hat g}\). Thus every state in the physical spectral subspace evolves with vanishing harmonic condition.

Let \(S_x\) be the extraction of reduced physical coordinates by spatial gauge choice, applied to the field and its \(D_t\) derivative. The gauge restoration uses only spatial derivatives on the retained covariant spatial slots, and hence depends on \(n\) and the fields without temporal frequency dependence. On solutions with \(H=0\), the original principal equations apply. Performing the spatial gauge reduction on them gives the physical Hilbert companion from the continuum calculation, including the tensor summand. In particular \(S_xT_x=T_{\rm phys,x}S_x\) on \(\operatorname{im}E_x\). This uses the shift and lapse equations of the symbol rather than individual frequency eigenvectors.

At the vacuum, \(S_0\) is an isomorphism on \(\operatorname{im}E_0\), from the finite physical identification and the identity on the species fields and their velocities. The projection \(E_x\) carries \(\operatorname{im}E_0\) isomorphically to \(\operatorname{im}E_x\) for small \(\|x\|_2\). One can use the bounded map \(E_xE_0+(I-E_x)(I-E_0)\), which is norm close to the identity and intertwines the projections. Now \(S_xE_x|_{\operatorname{im}E_0}\) remains close to \(S_0|_{\operatorname{im}E_0}\), hence is again an isomorphism by bounded inverse perturbation. Pull back the positive physical energy by \(S_x\) on the image of \(E_x\). Adding the four auxiliary Hilbert forms with their spectral projections gives a uniformly positive bounded symmetrizer, smooth in \(n\) and the admissible frozen backgrounds.

Consequently the non-tensor physical spectrum, including its continuous part, stays strictly below both auxiliary speeds, while the two tensor polarizations keep speed one. The component of operator-invertible covectors containing positive æther time is precisely \(u\cdot\xi>|\xi_\perp|\). All covectors strictly inside it are invertible by the companion resolvent and the temporal block, and its boundary is characteristic by the tensor modes. This is a frozen principal statement. A nonlinear Cauchy theory for the Hilbert continuum needs further estimates.

## Replay

The rational replay checks the subsidiary intertwining, exclusion of the physical cluster from the gauge-condition readout, and energy pullback for a family with increasing numbers of distinct speed values. It uses a finite principal fixture for the operator identities.

```text
python3 ch39-continuous-mediator-harmonic.py
```
