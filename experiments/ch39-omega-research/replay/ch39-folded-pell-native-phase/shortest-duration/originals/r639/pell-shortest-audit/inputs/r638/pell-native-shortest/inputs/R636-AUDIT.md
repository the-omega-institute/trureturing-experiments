# Pell audit for Books #8453

The R634 and R635 lower and upper calculations agree on all 39 and 40 coefficients, respectively. Their new coefficients are
\[
 C_{38}=47874110822378326792163292602962895571851/2^{111},\qquad
 C_{39}=158984891195930975439251103025669447645305/2^{111}.
\]
For either loss, the uniform all-word lower bounds and positive-reader witnesses give \(I(\eta)=P_d(\eta)+O(\eta^{d+1})\) for \(d=38,39\). The upper proofs select a finite native word at every sufficiently small positive real defect, with length \(n<31/\eta\). The interval probes verify particular words at particular defects. The global crossing and finite attainment at the proposed fixed-retention threshold remain open. [R634 lower](inputs/proofs/R634-C38-lower.md) · [R634 upper](inputs/proofs/R634-C38-upper.md) · [R635 lower](inputs/proofs/R635-C39-lower.md) · [R635 upper](inputs/proofs/R635-C39-upper.md)

## Correction to the R634 transport proof

The R634 lower proof defines \(d_i=\|\delta m_i\|_\infty/\eta^2\) for \(m=(b,q,T)\) and establishes \(M_i=d_i\). Its displayed estimate \(H_i\le2d\eta^2M_i\) gives \(2d\|\delta m_i\|_\infty\) in unscaled variables. Its next sentence uses an additional factor \(\eta\). The all-word loss error \(9\cdot3^d\eta^{d+2}\) already follows from the weaker phase inequality and mass contraction. The staggered transport calculation uses the extra factor.

Write \(r=V/U\), \(z=(r-1)/(r+1)\). A side of sign \(e\) has exact ratio multiplier \(1+\eta A\) with \(A=(1+eT/V)/(2(1-\eta))\). A center has \(A=-1\). Squaring and normalization scale \(U,V\) by the same factor. Therefore
\[
 \frac{z'-z}{\eta}=\Psi(\eta,J,z)=
 \frac{2rA}{(1+r)(1+r(1+\eta A))}.
\]
At \(\eta=0\), \(T=\eta J_T=0\) and all dependence on \(J\) vanishes. The row formula is analytic in the local box, where \(V\) stays away from zero. It follows that \(D_J\Psi=O(\eta)\). Backward summation over the fixed \(d\) rows then gives \(H_i\le Cd\eta^3M_i+2d\eta H_i\). Using \(M_i=d_i\) yields the intended \(O(\eta\|\delta m_i\|_\infty)\) phase bound. The unscaled derivative \(D_zm'=O(\eta^2)\) now gives \(O(\eta^3\|\delta m_i\|_\infty)\) for the phase contribution to the mass comparison. R635 includes this derivative argument. The repair establishes the needed order, and the exact jet receipts independently preserve the coefficient and gap values. [R634 transport proof](inputs/proofs/R634-C38-lower.md#uniform-analytic-and-physical-bounds) · [R635 refinement](inputs/proofs/R635-C39-lower.md#independent-transport-recurrence)

The two upper proofs use guarded phase blocks and verified anchor signs. At the zero-defect center the curvature is \(1/4\). In R634 a degree-19 phase displacement of unit coefficient costs \(+\eta^{38}/8\) at leading order. For C39 the bank-fourteen error \(O(\eta^{20})\) at \(Y_{19}\) costs \(O(\eta^{40})\), because the slope starts at degree 20. The lower proof's recentering to \(Y_{20}\) affects degree 40. The matching, phase schedules, interval probes, and lower transfer and convexity checks reproduced. [Exact comparison](verification/frontier.stdout) · [Replay receipts](replays/) · [Bounds receipts](verification/bounds.stdout)

## Latest issue peers

The updated issue API snapshot includes 309 comments on #7381 through 2026-12-15 07:29:16 UTC and 556 on #8453 through 06:52:10 UTC. The published Pell coefficients at degrees 35 and 36 match the common R634 and R635 coefficient prefix. The latest #7381 update now reports C39. Its coefficient matches both degree-39 arrays, and its experiment link is the merged degree-29 archive. The fixed-strength period exclusions in #8453 use accepted depth-tail crossing, matched coverage and closed-window hypotheses. The edit-distance exclusion concerns the prefix before the fixed 534-row suffix and the finite factors of the repeated 162-row word. The new #7381 comment reports R634's 457,790,614,831 depth-804 bound. R635 improves this conditional residual to 267,829,116,352. [Latest #7381 update](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7727234413) · [Merged degree-29 experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/3878) · [#7381 degree 36](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7726022850) · [#8453 degree 35 and depth 804](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7725299714) · [#8453 period and edit bound](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7724774392)

The #7381 device with memory distinguishes one-call calibration, the all-success history and the retry history. With \(p_1=19/200\) and \(p_2=611/5776\), the original batch probability is \(p_1^2p_2\). Independently thinning both calls after the first pass divides it by four. Each root attempt consumes \(4/p_1\) seed frames in expectation. Thinning after a first root failure changes the expected root attempts from \(1/p_2\) to \(2/p_2-1\). The exact probabilities and both costs agree with the peer. [#7381 conditional-history example](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7710316934) · [Arithmetic](verification/frontier.stdout)

The latest #8453 copy-resource sequence assumes known retention and a fixed finite promise on the slope of the dephased state. The two-state feasibility condition fits the success-scaled output generalized-eigenvalue interval inside the tensor-input interval. The finite-promise upper bound uses positive noise \(\delta=(1-r^2)t^2\), separated fixed nodes, and \(kx^2\to0\). The Hermite polynomial \(w-\sum_i(w-a_i)L_i(w)^2\) has value \(a_i\) and derivative zero at \(a_i\), with leading coefficient \(-H\). For two nodes \(H=2/[r(c-1)]^2\) and \(3!H^2=24/[r^4(c-1)^4]\), which gives the two-state constant. The equal-rate construction uses finite-node interpolation and positive residual slack. The resource review covers the proof structure and two-node leading constant. The resource-optimization scripts have no independent replay in this audit. [Two-state feasibility](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7725762315) · [Minimum-budget success rate](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7726062389) · [Two-slope fixed-success law](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7726333552) · [Finite-promise extension](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7726432264)

## Finite word-length obstruction

Keep the seed \((2,1,1,-2)/\sqrt{10}\), reader \(ZZ+ZX+XZ-XX\), the 64 addresses pinned at \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), and common retention \(1-\eta\). Let \(n\) count chronological rows and \(m\) count centers. Define
\[
 H=\log(4/3),\quad
 \ell=\log\frac{1-\eta/2}{1-\eta},\quad
 \Delta=2\ell+\log(1-\eta),\quad
 Q=\lfloor H/\ell\rfloor,\quad
 \theta=H/\ell-Q.
\]
For \(0<\eta\le1/20\), \(|y_{\rm end}|\le\eta^2\) and \(n\eta\le7\), the necessary count condition is
\[
 \left|(n-3m-Q)+m\frac{\Delta}{\ell}-\theta\right|\le5602\eta. \tag{1}
\]
If also \(\theta+5602\eta<1\), then \(n-3m\le Q\) and \(m\ge(\ell/\Delta)\max(0,\theta-5602\eta)\). The following length bound under the phase, defect and fractional-part conditions holds at every length.
\[
 n\eta\ge \frac{\eta(H-2801\eta^2)}{\ell}
 +\eta\left(3-\frac{\Delta}{\ell}\right)\frac{\ell}{\Delta}
             \max(0,\theta-5602\eta). \tag{2}
\]

The initial phase is \(-H\). R620's exact ratio factors bound each absolute phase increment by \(-\log(1-\eta)\le(20/19)\eta\). Bounding every cut from both endpoints gives
\[
 |y_i|\le \big(H+(20/19)n\eta+\eta^2\big)/2<4
\]
when \(n\eta\le7\). The invariant \(b+q\le2\eta^2,\ |T|\le\sqrt2q\) gives plus radius \(1-2b-q\ge99/100\), so \(V=(1-2b-q)/\sqrt{1+\exp(-2y_i)}>1/128\) using \(e^4<64\). A center adds exactly \(\log(1-\eta)\). A side of sign \(e\) adds \(\ell+\log(1+e\eta T/((2-\eta)V))\). Since \(|T|<3\eta^2\), the absolute log correction is at most \(400\eta^3\). Summing gives
\[
 |(n-3m)\ell+m\Delta-H|\le2801\eta^2.
\]
Divide by \(\ell\ge\eta/2\) to obtain (1). With \(\theta+5602\eta<1\), an integer \(n-3m-Q\ge1\) would violate (1) since \(m\Delta/\ell\ge0\). Substitute the lower bound on \(m\) back into the absolute estimate to obtain (2) for \(n\eta\le7\). For \(n\eta>7\), the right side of (2) is at most \(2H+6<7\). Indeed \(\ell'(\eta)=1/[(1-\eta)(2-\eta)]\), \(\Delta'(\eta)=\eta\ell'(\eta)\), and the monotonicity of \(\ell'\) gives \(\eta\ell/2\le\Delta\le\eta\ell\). [Mass and phase invariants](inputs/proofs/R620-invariants.md) · [Earlier phase sum](inputs/proofs/R630-phase.md)

At the certified point \(\eta=2^{-30}\), \(Q=617792545\) and \(0.981427<\theta<0.981428\). A native word meeting \(|y_{\rm end}|\le\eta^2\) requires at least 6,940,558,754 rows. The certificate uses rational outward logarithms. [Exact finite probes](verification/frontier.stdout)

For \(d=38\) or \(39\), let \(N_d(\eta)\) be the shortest length meeting \(|D-P_d|\le M\eta^{d+1}\), for either loss separately and a sufficiently large fixed \(M\). The archived upper proofs ensure existence for all sufficiently small positive defects. Their lower-proof localization gives \(|y_{\rm end}|\le\eta^2\) eventually. The absolute count estimate and \(3-\Delta/\ell>0\) give \(\liminf_{\eta\downarrow0}\eta N_d(\eta)\ge2H\). The lower-proof witnesses \(A^j\mathcal A\) at exact matching defects have \(j\eta=H+O(\eta)\) and length \(2j+O(1)\), proving equality. Choose \(Q=j^2\), \(\theta=1-1/j\), and the defect determined by \(\ell=H/(Q+\theta)\). Then \(\eta=O(j^{-2})\), so the hypothesis of (2) holds eventually and \(\limsup_{\eta\downarrow0}\eta N_d(\eta)\ge2H+6\). The existing upper construction bounds the limsup by \(31\). [R634 exact matching sequence](inputs/proofs/R634-C38-lower.md#all-word-bound-and-sharpness) · [R635 exact matching sequence](inputs/proofs/R635-C39-lower.md#phase-localization-and-sharpness)

The next finite target is phase coverage at the shortest admissible count layer \(n-3m=Q\) on compact subintervals of \(0<\theta<1\). Equation (1) restricts \(m\) to a bounded integer neighborhood of \(\theta\ell/\Delta\). The next term in the exact row expansion is the signed adjacent-side lag times \(\eta^3/8\). Its extrema at these counts, with native reachability and a winning terminal suffix fixed, determine whether coarse coverage can occur at this layer or whether the word needs a longer count layer. The finite obstruction above supplies the necessary count and length estimates. A matching uniform upper constant remains open. [Lag expansion](inputs/proofs/R630-phase.md) · [Native lift and phase schedule](inputs/proofs/R635-C39-upper.md)

## Evidence and ownership

The experiment proof and replay belong in trureturing-experiments. The pinned formal model belongs in trureturing. The roadmap and hosted CI and Pages belong to trureturing-books. Root handles tracked changes and delivery. Local checks used Python exact arithmetic on experiment evidence.

The initial bounds replay omitted the upstream jet receipts. Both runs succeeded when supplied the fresh matching receipts, and the initial failures are retained. Ten archive stages matched the original stdout, stderr and exits. The separate verifier independently compared the coefficient arrays, evaluated the alternating transport recurrence in both orientations, and certified finite length points. [Initial archive receipts](verification/archive.stdout) · [Corrected replay](verification/bounds.stdout) · [Independent verifier](verify_frontier.py)

The scientific-critical-thinking skill guided evidence appraisal. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)
