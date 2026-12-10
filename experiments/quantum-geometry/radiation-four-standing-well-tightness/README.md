# Polynomial energy tightness at the four-standing outer wells

For the actual four-standing radiation Hamiltonian, let \(P_{\rm out}\) be the established projection onto the two outer well centers. For each \(0<\gamma<1\), a positive reference form at the wells has pointwise energy spread of order \(h^\gamma\) in the sense of spectral tightness, where \(h=c-t\) is the distance to the first critical reading. This controls the physical normal coordinates at any scale growing as a small negative power of \(h\). It applies to the full outer range, including the part of that range whose oscillator-channel completeness is open.

Use the positive analytic drift clock, put \(\sigma=-\log h\), and let \(A(t)\) and \(U_t=U(t,t_0)\) be the full Hamiltonian and its strictly precritical unitary evolution from a fixed source. Let \(W=1+\sum_{j=1}^4 N_j\) be the total physical oscillator weight. Write \(p_c=-A_4(c)\) for the nonnegative critical quartic and \(R_h=h^3\operatorname{AW}(p_c)\), where \(\operatorname{AW}\) uses physical coherent states. Use the physical dilation symbol \(m\) from the integrated normal estimate. The established energy form and outer inverse limit are
\[
 B_h=C_0-h^3 A(t)+h^2m^w,\qquad
 J=\operatorname{s\!-\!lim}_{h\downarrow0}U_t^*B_h^{-1}U_t
      = a(1-P_{\rm out})+bP_{\rm out},
 \qquad a=C_0^{-1},\quad b=E_*^{-1}>a .
 \tag{1}
\]
Here \(E_*=C_0-F(K)\), with \(F(v)=-\kappa v^4+Cv^3\) on either positive-cubic ray, \(K=3C/(4\kappa)>0\). The work uses the outer projection and individual center projection manuscripts at SHA-256 0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f and f36fea8ce99f02c4d9cf59b9b0e433bbcb5ae216103e3c7c1f0de6901c97b6b1. [Actual four-standing threshold and critical Hessians](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) [Total outer projection](https://github.com/the-omega-institute/trureturing-experiments/blob/6c4e84f0e96d444d55befa0ba02c320883127a41/experiments/quantum-geometry/radiation-four-standing-outer-weight/README.md) · [Separate well projections](https://github.com/the-omega-institute/trureturing-experiments/blob/646f1f47ae757e74770c29d0fb6f14daab7034f2/experiments/quantum-geometry/radiation-four-standing-center-projections/README.md)

## Energy observable near a moving center

Use \(Z=hz\) in the fixed physical quadratures \(z\). All four pairs then have Weyl parameter \(h^2\). Near each center choose its fixed canonical ray chart \((x,\eta,U)\) with oriented center coordinate \(v=h x=K\). Denote the scaled normal coordinates in this chart by \(n=h(\eta,U)\), and its scaled conjugate momentum by \(p=h\eta\). By the definite Hessian of the critical quartic and its vanishing on the null ray,
\[
 p_c(v,n)=v^2 B_2(n)+v Q_3(n)+Q_4(n),
 \qquad B_2>0 .
\]
On a sufficiently small fixed neighborhood of the center it follows that \(p_c\asymp |n|^2\) and
\(\partial_v p_c=(2/v)p_c+O(|n|^3)\). We retain the full quartic. Fixed affine shifts used for individual channel constructions are unnecessary for these estimates.

Choose two real compact smooth cutoffs \(\chi_j(Z)\) with disjoint supports in small neighborhoods of the respective centers, and equal to one on smaller neighborhoods. Replace the correction \(h^2m^w\) in \(B_h\) by the Weyl operator with physical symbol
\[
  \widetilde m_h(z)=
       \left(1-\sum_j\chi_j(hz)\right)h^2 m(z)
                           +\sum_j\chi_j(hz)K_j h\eta_j .
\]
The symbol equals \(K_jp_j\) near its center. Write \(\widetilde B_h=C_0-h^3 A(t)+\widetilde m_h^{\,w}\) and \(D_h=\widetilde B_h-E_*\). The difference \(\widetilde m_h-h^2m\) is supported in fixed compact sets of \(Z\) separated from zero. On those sets it and all its fixed scaled derivatives are uniformly bounded, and its value is at most \(C\sqrt{p_c(Z)}\) in absolute value: \(p_c\) controls the normal coordinates there, and \(h^2|m(z)|\le C\sqrt{p_c(hz)}\) globally. Coherent-state comparison loses \(O(h^2)\) in operator norm for the difference. Since \(|\sqrt{p_c(Z)}|=\sqrt h\sqrt{p_c(Z)/h}\), the positive-form Schwarz and the bound \(B_h\ge1+c(R_h+h^4W^2)\) in (1) give
\[
                  \|B_h^{-1/2}(\widetilde B_h-B_h)B_h^{-1/2}\|
                                \le C\sqrt h .                  \tag{2}
\]
Thus the two forms are uniformly equivalent, share the domain \(D(W)\), and \(\widetilde B_h^{-1}-B_h^{-1}=O(\sqrt h)\) as bounded operators. In particular the pulled inverse limit (1) is the same for \(\widetilde B_h\).

Write \(\operatorname{dist}(Z,\mathcal W)\) for Euclidean distance to the set \(\mathcal W\) of the two centers. For small \(h\), the full anti-Wick lower bound gives
\[
 D_h\ge -C h+c R_h+
           c\,\operatorname{AW}\big(\min(1,\operatorname{dist}(hz,\mathcal W)^2)\big).
 \tag{3}
\]
For detail the Weyl symbol is \(p_c(Z)/h+q(Z)+\widetilde m_h(Z/h)+e_h(Z)\) with \(q=C_0+\partial_t A_4(c,Z)-A_3(c,Z)\) and \(|e_h(Z)|\le Ch\langle Z\rangle^4\), including fixed derivatives. Converting its polynomial part to anti-Wick adds a term of this same size. For the order-two part one keeps the actual symbol in the anti-Wick readout and uses a bounded \(O(h^2)\) error from Gaussian comparison. Its second physical derivatives are \(O(h^2)\), including the scaled cutoff derivatives where \(|z|\asymp h^{-1}\). Globally \(|\widetilde m_h|\le C\sqrt{p_c(Z)}\). In each well chart the scalar part \(q(v,0)-E_*=F(K)-F(v)\) has a definite quadratic lower bound there. Its off-axis difference is \(O(|n|)\). The linear terms and \(\widetilde m_h\) cost arbitrarily small fixed fractions of \(p_c/h\) plus \(Ch\) by Young's inequality. On the complement in a fixed ball, the strict gap on the critical lines and \(p_c/h\) give a positive lower bound and permit retaining a fixed fraction of \(p_c/h\). At infinity the drift quartic in \(q\) absorbs the \(O(h\langle Z\rangle^4)\) errors and gives a positive multiple of \(|Z|^4\). These lower bounds give (3), with a single small fixed coefficient \(c\). The corresponding upper bound is
\(\widetilde B_h\le C\,\operatorname{AW}(1+p_c(hz)/h+|hz|^4)\), by the same comparisons. Both estimates hold in the fixed physical coherent representation.

## Differential estimate and weighted spectral separation

In the following form derivatives are pulled back to the fixed initial Hilbert space. The common strict graph flow preserves \(D(W^2)\) in both directions and hence also \(D(W)\) by Hilbert-scale interpolation. As in the separate center projection proof, integration of the graph product-rule identity extends the scalar form derivative to the common domain \(D(W)\) on every compact strict interval. Coercivity and all symbol estimates below are uniform for sufficiently small \(h\). Write a dot for the \(\sigma\) derivative after pullback. We keep the \(U_t\) factors explicit.

Fix \(0<\gamma<1\). We claim the upper form estimate
\[
   \dot{(U_t^*D_h U_t)}+\gamma U_t^*D_h U_t
            \ \le\ C h U_t^*\widetilde B_h U_t+C U_t^* A_{{\rm out},h}U_t .
 \tag{4}
\]
Here \(A_{{\rm out},h}\) is positive and can be chosen as
\[
 A_{{\rm out},h}
  =\operatorname{AW}\big((1-\theta(hz))^2
                               (1+p_c(hz)/h+|hz|^4)\big),        \tag{5}
\]
with a real smooth compact \(\theta(Z)\) equal to one near both centers. Its transition lies where the locally signed estimate below is still in force. Choose \(\chi_j\) to equal one on that local region from the outset.

To prove (4), compute the log-time derivative of \(-h^3 A\) before quantization as \(3h^3 A-h^4\partial_t A\). The additional local correction is \(Kp=Kh\eta\). Its explicit derivative is \(-Kp\), and its Hamilton contribution is \(-K h^2\partial_x A=-K h^3\partial_v A(t,Z/h)\), where \(\partial_v\) acts in the scaled polynomial at fixed \(h,n\). From the quartic and cubic Taylor expansion the pure axial terms of \(\dot D_h+\gamma D_h\) are
\[
      (v-K)F'(v)+\gamma(F(K)-F(v)).
\]
These are bounded above by a negative multiple of \((v-K)^2\) on a sufficiently small fixed neighborhood, since the quadratic coefficient is \((1-\gamma/2)F''(K)<0\). The leading normal terms are
\[
       \frac1h\bigl((-3+\gamma)p_c+K\partial_v p_c\bigr).
\]
On a smaller fixed neighborhood their coefficient is strictly negative relative to \(p_c/h\), since at \(v=K,n=0\) the ratio tends to \(-1+\gamma<0\). The \(O(|n|^3)\) error is absorbed by narrowing the neighborhood. All terms from \(q\) and its derivatives beyond the pure axial part cost \(O(|n|)\), including \(\gamma Kp\) and the explicit \(-Kp\). Their scalar contribution is bounded by an arbitrarily small fixed fraction of \(p_c/h\) plus \(Ch\). Fixed Taylor remainders in \(h\) have bounds \(O(h)\) on this compact set. Thus the principal derivative bound is \(Ch\) in fixed smaller neighborhoods of the wells.

Away from those neighborhoods the uncorrected dilation estimate in absolute value bounds the derivative by \(C(1+p_c/h+|Z|^4)\). Where a modification cutoff is active, its compact support gives the same bound. For that last assertion, the physical generator entering the scaled log Hamilton bracket is \(\mathcal H_h(Z)=h^3 A(t,Z/h)\). The corresponding Poisson factor is one after rewriting the physical bracket \(h\{\cdot,A(t)\}\) on functions of \(Z\), since \(h \{\cdot,A(t)\}_{z}=h^3\{\cdot,A(t,Z/h)\}_Z\). Its leading term is \(-p_c(Z)/h\). The scaled modification has bounded first derivatives there, and its bracket with \(p_c/h\) is bounded by \(C(1+p_c/h)\) on its transition, which has a fixed positive angular gap or lies outside the null points in other directions. More precisely, where its derivative can meet the critical lines, the modification and its scaled longitudinal derivative vanish to first order in \(n\), while \(\partial_v p_c=O(|n|^2)\) and \(\partial_n p_c=O(|n|)\). The possibly nonzero normal derivative of the modification in the conjugate longitudinal direction pairs with \(\partial_v p_c\). Transverse derivatives of the modification at \(n=0\) vanish, since both \(h^2m\) and \(Kp\) are multiples of \(p\) there. Therefore the bracket is \(O(|n|^2/h)\) near the lines throughout these supports. This uses that all modifications are in smaller angular cones where \(m=x\eta\) at the physical radii in question. Taking \(\theta=0\) outside the locally signed region and choosing a plateau inside gives the derivative upper bound by \(Ch+C(1-\theta)^2(1+p_c/h+|Z|^4)\) globally. One can take the quotients by \(1-\theta\) only where it equals one, because throughout its transition the local upper bound \(Ch\) already holds.

The Moyal and Gaussian errors preserve (4). For the unmodified observable, they are bounded by \(C(h^3 W+h^2)\) as in the integrated normal estimate. The additional compact scaled modification has bounded fixed derivatives in \(Z\). Its Poisson expression has derivative bounds \(O(h^{-1})\) there, so Gaussian comparison at variance \(h^2\) loses \(O(h)\) as an operator. The third Moyal terms for its commutator in the log clock have factor \(h^4\) relative to the principal contraction and an \(O(h^{-1})\) derivative amplitude, hence are \(O(h^3)\) in norm. All compact terms vanish outside the differentiated support. The global error \(h^3W+h^2\) is dominated by \(Ch\widetilde B_h\), since \(h^4W^2\) and the identity are controlled by the form. This proves (4).

For a fixed small energy interval \(I\) around \(E_*\) one has the stronger operator estimate
\[
       \|A_{{\rm out},h}^{1/2}\mathbf1_I(\widetilde B_h)\|^2\le C h,
               \qquad A_{{\rm out},h}\le C\widetilde B_h .         \tag{6}
\]
The second bound is immediate from (5) and the outer comparisons. We provide the weighted argument for the first. Choose a real smooth nonnegative \(\zeta(Z)\) equal to one near the centers, supported strictly inside the plateau of \(\theta\). For every \(\lambda\in I\),
\[
 \widetilde B_h-\lambda
       \ge c\,\widetilde B_h-C\,\operatorname{AW}(\zeta(hz)).
 \tag{7}
\]
In fact the same positive part \(p_c/h+q\) as in (3) gives a uniform strict gap outside the region where \(\zeta=1\), for the whole band \(I\) sufficiently small. Retain there fixed fractions of \(1+p_c/h+|Z|^4\), using the angular gap off the critical lines and the drift at large radius. Inside the well neighborhoods the negative constant is absorbed by \(C\zeta\). Applying coherent comparison and the upper energy bound following (3) proves (7).

Let \(u\) be an eigenvector of \(\widetilde B_h\) at \(\lambda\in I\) and \(v=(1-\theta(hz)^w)u\). The energy separation proof for the center projections applies to \(\widetilde B_h\). Its scaled symbol differs from that of \(B_h\) by a compact smooth term, uniformly bounded with fixed derivatives and bounded by \(C\sqrt{p_c}\) in magnitude. Thus the same local reciprocal estimates on the compact transition of \(\theta\) and the separated-support argument for \(m_h\) hold. In particular \(\|[\widetilde B_h,\theta(hz)^w]u\|\le C_N h^N\|u\|\) for every \(N\). Using its eigenvalue equation gives
\[
 \langle v,(\widetilde B_h-\lambda)v\rangle\le C_N h^N\|u\|^2 .
\]
The \(\operatorname{AW}(\zeta(hz))\) expectation on \(v\) has the same arbitrary-order bound, because \(\zeta\) and \(1-\theta\) have fixed separated supports in \(Z\). To check it, Gaussian expansion at variance \(h^2\) writes its Weyl symbol as finite derivatives of \(\zeta\) plus an arbitrary-order bounded remainder. All the retained products with \(1-\theta\) vanish by support separation. These statements hold on the operator domains since \(\theta^w\) is smoothing at fixed \(h\). By (7), \(\widetilde B_h[v]\le C_N h^N\|u\|^2\). The energy-band eigenvalue count is \(O(h^{-8})\) as before, since \(\widetilde B_h\ge c h^4W^2\). Summing the operator bound with a sufficient power gives
\[
 \|\widetilde B_h^{1/2}(1-\theta(hz)^w)\mathbf1_I(\widetilde B_h)\|
                    \le C_N h^N .
\]
To pass to the form (5), put \(b_0(Z)=1+p_c(Z)/h+|Z|^4\). The Weyl product of the two \(1-\theta\) factors with \(\operatorname{AW}(b_0(hz))\) gives
\[
 A_{{\rm out},h}[v]
    \le C\widetilde B_h[(1-\theta(hz)^w)v]+C h\widetilde B_h[v].
\]
Indeed the zeroth product is \((1-\theta)^2 b_0\). The compact product errors are \(O(h)\) in norm since the Weyl parameter is \(h^2\) and the compact derivatives have at most amplitude \(O(h^{-1})\). The polynomial heat correction at infinity is \(O(h^3W+h)\) in forms, by the physical degree-two bound. The two \(1-\theta\) factors can each be expanded as identity minus compact, so the claimed bounded compact errors follow from finite polynomial Weyl multiplication and the smooth compact product estimate. This proves (6) using the weighted eigenvector bound and the bounded energy on the band.

## Limiting scaled inverse and pointwise tightness

Let \(d_\gamma>0\) be a fixed constant large enough that
\[
           C_h=d_\gamma+h^{-\gamma}D_h\ge1
\]
for small \(h>0\), using (3). Its form domain is \(D(W)\) and \(C_h\ge c \widetilde B_h\) uniformly after increasing \(d_\gamma\), since \(\widetilde B_h=E_*+h^\gamma(C_h-d_\gamma)\). Put
\[
               L_h=U_t^* C_h^{-1} U_t .
\]
Inverse differentiation in the form variable is legitimate on each compact strict interval by the form difference identity used for (1). Its derivative is the negative insertion of the derivative of the pulled \(C_h\) between its two inverses. For \(f\in H\) write \(v_h=C_h^{-1}U_t f\), \(\ell_h=\langle f,L_h f\rangle\). The derivative of \(h^{-\gamma}\) in \(\sigma\) gives the left side of (4) times \(h^{-\gamma}\). The term from \(Ch\widetilde B_h\) is bounded on \(v_h\) by \(C h^{1-\gamma}\ell_h\), since \(C_h[v_h]=\ell_h\).

Split \(v_h=v_{\rm low}+v_{\rm high}\) by the spectral projection \(\mathbf1_I(\widetilde B_h)\). No spectrum lies below \(I\) for small \(h\), by \(D_h\ge-Ch\). By (6),
\[
 A_{{\rm out},h}[v_{\rm low}]\le C h\|v_h\|^2\le Ch\ell_h .
\]
On the high subspace \(D_h\ge d_I>0\) for a fixed \(d_I\). The other estimate in (6) and the scalar inequality
\(\sup_{E\ge E_*+d_I} E/(d_\gamma+h^{-\gamma}(E-E_*))^2\le C_I h^{2\gamma}\)
give \(A_{{\rm out},h}[v_{\rm high}]\le C h^{2\gamma}\|f\|^2\). The positive form Schwarz inequality bounds their mixed terms by the sum of these two estimates times a fixed factor. Thus
\[
         \dot\ell_h\ge -C h^{1-\gamma}\ell_h-C h^\gamma\|f\|^2 .
 \tag{8}
\]
The scalar integrating factor for its first term is bounded and tends to one, and the last error is integrable in \(\sigma\). More explicitly multiply \(L_h\) by \(\exp[-C h^{1-\gamma}/(1-\gamma)]\), and add to this bounded operator the scalar identity times the integral of \(C h^\gamma\) with that factor from a fixed strict reading to the current reading. The resulting operators increase in form order and are uniformly bounded. Hence \(L_h\) has a positive strong limit \(L_\gamma\).

For a fixed \(f\perp\operatorname{Ran}P_{\rm out}\), (1)–(2) imply \(\|(\widetilde B_h^{-1}-a)U_t f\|\to0\). As \(C_0\notin I\), the low band receives norm tending to zero. On the high band \(C_h^{-1}\) has norm \(O(h^\gamma)\). Thus \(L_\gamma f=0\). On the outer range \(L_\gamma\) is injective. If a nonzero \(f\) in that range had \(\langle f,L_\gamma f\rangle=0\), integrate (8) with its integrating factor to infinity. It would imply \(\ell_h\le C h^\gamma\|f\|^2\) with one fixed constant for the datum. On the other hand for each fixed \(\delta>0\), the outer inverse limit and spectral separation give
\(\|\mathbf1_{\{D_h\le\delta\}}(\widetilde B_h)U_t f\|\to\|f\|\).
The spectral theorem yields
\[
 h^{-\gamma}\ell_h\ge
       \frac{\|\mathbf1_{\{D_h\le\delta\}}U_t f\|^2}
                    {d_\gamma h^\gamma+\delta}.
\]
Sending \(h\) to zero and then \(\delta\) to zero contradicts the upper bound. This proves that the positive limiting inverse has dense range in \(\operatorname{Ran}P_{\rm out}\).

It follows that for every fixed \(f\in\operatorname{Ran}P_{\rm out}\)
\[
  \lim_{M\to\infty}\limsup_{h\downarrow0}
       \|\mathbf1_{\{h^{-\gamma}D_h>M\}}U_t f\|=0 .                \tag{9}
\]
For \(f=L_\gamma g\) use \(U_t L_h g=C_h^{-1}U_t g\), whose norm above energy \(C_h>M+d_\gamma\) is at most \(\|g\|/(M+d_\gamma)\). The strong convergence \(L_hg\to L_\gamma g\) preserves this bound in the upper limit. Extend to the whole outer range using density and contractivity of the spectral cutoffs and unitaries.

The same estimate gives a pointwise phase-space bound. Apply (3) to \(\mathbf1_{\{h^{-\gamma}D_h\le M\}}U_t f\), whose nonnegative shifted energy \(D_h+Ch\) has quadratic form at most \((M h^\gamma+Ch)\|f\|^2\). Replace the spectrally cut vector by \(U_t f\) in coherent-state restriction norms with the error (9). Markov's inequality and then \(M\to\infty\) show tightness at scale \(h^{\gamma/2}\) of the distance from \(hz\) to the centers, and at scale \(h^\gamma\) of \(p_c(hz)/h\), pointwise as \(h\downarrow0\). More precisely each quantity divided by the indicated power has phase-space probability beyond increasing fixed thresholds tending to zero in the iterated upper limit. In each fixed small center neighborhood \(p_c(hz)\ge c h^2|\zeta|^2\) in its original physical ray chart. Thus \(h^{(1-\gamma)/2}\zeta\) is tight there. Also \(h^{1-\gamma/2}(x-K/h)\) is tight there by the distance bound. These estimates apply to every outer state. The remaining gap to the longitudinal oscillator width \(h^{-1/4}\) and fixed transverse oscillator occupations is relevant to completeness of the constructed incoming channels.

## Replay

The standard-library diagnostic checks the two pinned input manuscripts, the exact axial and normal drift inequalities in representative compact well neighborhoods, and the scaled inverse inequalities on both sides of a fixed energy gap. The pointwise tightness claim follows from the form estimate, weighted spectral separation, and strong inverse limit proved above.

```sh
python ch39-radiation-four-standing-well-tightness.py \
  --outer ../radiation-four-standing-outer-weight/README.md \
  --centers ../radiation-four-standing-center-projections/README.md
```
