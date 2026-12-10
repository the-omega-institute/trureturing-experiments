# Compact critical-arrival exclusion in four-standing radiation

The four-standing quantum endpoint kernel, after removal of the two known moving-well families, has zero asymptotic weight on every fixed compact cubic-scale set in a critical ray chart. This includes packets on the leading separatrix whose classical arrival reading is exactly critical. The proof uses an exact logarithmic observable in a one-dimensional comparison evolution and transfers its estimate to the actual coupled Weyl family.

Let \(h=c-t\) be the distance to the first critical reading in the positive analytic drift clock, \(\sigma=-\log h\), and \(\lambda=h^{1/3}\). Let \(K_h\) project onto the kernel of the weak coisometric forward endpoint from \(t\). Let \(P_h^{\rm out}\le K_h\) be the projection onto the two known outer well ranges at this reading, and set \(R_h=K_h-P_h^{\rm out}\). These projections transport by the strict precritical unitaries. In a fixed critical ray chart use \(X=h^{2/3}x,\ P=h^{1/3}\eta,\ Q=h^{1/3}U\), with the scaling unitary \(\mathcal D_h\) and Weyl parameters \(h\) longitudinally and \(h^{2/3}\) transversely. For every smooth compactly supported symbol \(b(X,P,Q)\) in such a chart,
\[
                           \|b^w\mathcal D_h R_h\|\longrightarrow0 .
 \tag{1}
\]
The cubic-scale regular, zero-position and early-escape theorems give this conclusion on compact sets separated from the leading critical-arrival set, with a positive power of \(h\) on each such fixed compact. The finite transverse normal form uses the actual coefficients and certified finite frequency gaps. The critical-arrival and outward-capture manuscripts used here are pinned to SHA-256 \(\mathtt{bb919407721d4f734d25ea0956d463952dbf526a847dea9bddd845be229f78e1}\) and \(\mathtt{ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a}\). [Critical-arrival canonical coordinates](https://github.com/the-omega-institute/trureturing-experiments/blob/88a829636a75f363f58919b7dd4b3c6a2d686d4d/experiments/quantum-geometry/radiation-four-standing-critical-arrival/README.md) · [Regular cubic-scale transport](https://github.com/the-omega-institute/trureturing-experiments/pull/2715) · [Finite transverse normal form](https://github.com/the-omega-institute/trureturing-experiments/pull/2724) · [Outer completeness](https://github.com/the-omega-institute/trureturing-experiments/pull/2735) · [Quantum outward capture](https://github.com/the-omega-institute/trureturing-experiments/pull/2751)

## Canonical coordinates on a compact saddle neighborhood

It suffices first to treat a small fixed neighborhood of the limiting saddle on a positive-cubic outward branch. The leading scalar Hamiltonian is \(E=CX^3-aX^2P^2-jX^2\), where \(j=2\sum_j\omega_j J_j\) in transverse Williamson actions. Its remaining flight time \(T\) from the level \(X\) is smooth there and satisfies \(\{T,E\}_{X,P}=-1\). Write \(\delta=T-1\). The leading material derivatives in logarithmic time are \(\delta'=\delta,\ E'=-2E,\ J_j'=-2J_j/3\). The actual local transverse normal form has a scalar diagonal generator \(E_\lambda\) in \(ih\partial_\sigma\), with a divided error \(O(\lambda)\) on the matched guards. Each diagonal block uses the physical transverse oscillator number \(n\), so \(J_j= h^{2/3}(n_j+\tfrac12)\) in that block. In particular a block below a fixed reference action remains below it at every later \(\sigma\).

Use the corrected detuning \(q=\delta_\lambda\) of the critical-arrival proof, with \(q=\delta+O_{C^k}(\lambda)\) and
\[
 q'=(1+O_{C^k}(\lambda))q+O_{C^k}(\lambda^4).
\]
Complete it to a smooth local canonical chart \((q,p)\) with \(p=-E+O_{C^k}(\lambda)\), uniformly for small \(J\). For example in the original canonical variables \((\delta,-E)\), \(\partial_\delta q=1+O(\lambda)\). Solve for \(\delta\) using \(q\) and \(-E\) and integrate \(1/\partial_\delta q\) in the old momentum at fixed \(q\) to form the new momentum. This gives \(\{q,p\}=1\) and the asserted derivative bounds. Its material derivative is \(p'=-2p+O_{C^k}(\lambda)\).

Here are the quantum coordinate and time conventions. After transporting the physical longitudinal wave to the \(X\) position representation, \(P=hD_X\), with \(D_X=-i\partial_X\). The time-dependent dilation adds the real Weyl row \(-\tfrac23 XP\) to the generator in \(ih\partial_\sigma\). This follows by differentiating \(h^{-1/3}\psi(h^{-2/3}X)\). At fixed \(X,D_X\), explicit differentiation of a symbol in the \(h\)-Weyl representation has row \(\partial_\sigma a-P\partial_Pa\). The first term includes \(J'=-2J/3\) and \(\lambda'=-\lambda/3\). Thus this dilation and the explicit derivative together give the stated material derivatives in the instantaneous cubic chart.

A smaller compact real canonical chart can be implemented blockwise by a unitary with fixed-derivative Weyl errors \(O(h^2)\) on nested fixed guards. To see this, separate the translation and linear symplectic map at the center of the chart, quantized respectively by the Weyl translation and the metaplectic operator. The remaining local symplectic map has derivative identity at the center. Rescaling its displacement towards the center gives a smooth local symplectic isotopy from the identity. Its vector field is Hamiltonian on the chart, by the Poincaré lemma in a ball, and a smooth compact extension of its generator agrees on a smaller nested ball along the isotopy. Quantize that extension as a real Weyl Hamiltonian in the bounded isotopy parameter, with evolution divided by \(h\). For a fixed smooth localized symbol, differentiating its transported quantization and using the odd Weyl commutator expansion gives error \(O(h^2)\) by integration. More terms give arbitrary powers away from the transport support with fixed graph weights. For the connection, let \(V_\theta\) satisfy \(ih\partial_\theta V_\theta=G_\theta^w V_\theta\), \(V_0=1\), for the compactly extended isotopy, and let \(\Phi_\theta\) be its classical flow. With \(\mathcal E=\partial_\sigma-P\partial_P\), differentiation at fixed longitudinal coordinate and differential operator gives the exact identity
\[
 -ih V_1^*\partial_\sigma V_1
          =-\int_0^1 V_\theta^*(G_\theta+\mathcal E G_\theta)^w V_\theta\,d\theta .
\]
The \(\partial_\sigma\) in \(\mathcal E\) includes the derivatives of the block actions and \(\lambda\). The term \(G_\theta\) comes from \(\partial_\sigma h^{-1}=h^{-1}\). Applying the same bounded-parameter Egorov estimate under this integral gives the connection symbol \(-K\) up to \(O(h^2)\), with \(K=\int_0^1(G_\theta+\mathcal E G_\theta)\circ\Phi_\theta\,d\theta\). Its classical sign and derivative follow from the identity
\[
 \mathcal E\{f,G\}=\{\mathcal E f,G\}+\{f,\mathcal E G+G\}.
\]
Indeed if \(Y=-P\partial_P\), then \([Y,X_G]=X_{G+YG}\), with \(X_G f=\{f,G\}\). Differentiate \(\Phi_\theta\) in \(\sigma\) and subtract \(Y\) at the output from the input derivative \(Y\). Pulling that variation back by \(\Phi_\theta\) and integrating its Hamilton vector gives \(X_K\). Thus \(\mathcal E(f\circ\Phi_1)=(\mathcal E f)\circ\Phi_1+\{f\circ\Phi_1,K\}\). The connection \(-K\) cancels the second term in the material derivative. Translation and linear symplectic connections have exact affine and quadratic rows, as follows by the same calculation for their affine or quadratic generators, whose Weyl brackets terminate at first order. The constructions are smooth in \(J,\lambda\) on a fixed small parameter neighborhood and their explicit \(\sigma\)-derivatives are uniformly bounded. The divided canonical error is \(O(h)\) on the local guards.

In the new position representation \(q\), momentum is \(p=hD_q\). Its explicit time derivative is \(-p\). If \(\mathscr H_\lambda(q,p,J)\) is the actual retained scalar symbol after the canonical change, then the material derivatives give
\[
 \partial_p\mathscr H_\lambda=q+O_{C^k}(\lambda)q+O_{C^k}(\lambda^4),
 \qquad
 \partial_q\mathscr H_\lambda=p+O_{C^k}(\lambda).                     \tag{2}
\]
Indeed the first follows from \(q'=\{q,\mathscr H_\lambda\}_{q,p}\), and the second from \(p'=-p-\partial_q\mathscr H_\lambda\). At \(\lambda=0\) both identities are exact. Shrink to a fixed rectangular guard \(|q|<q_1,\ |p|<p_1,\ \sum J_j<J_1\), centered at the longitudinal saddle and containing the smaller neighborhoods that will be tested. Integrating (2) in \(p\) starting at zero gives
\[
 \mathscr H_\lambda=qp+C(J,\lambda)+V(q,J,\lambda)
                  +q B(q,p,J,\lambda)+F(q,p,J,\lambda).
 \tag{3}
\]
Here \(V,B=O_{C^k}(\lambda)\), \(F=O_{C^k}(\lambda^4)\), and \(V\) is independent of \(p\). Its value at zero can be included in \(C\). The fixed rectangular guard allows the integrations at every contained \(q,J\). The coefficients may be constructed by integrating the two indicated error terms in \(\partial_p\mathscr H_\lambda\) separately.

## A global scalar comparison

Extend (3) from a smaller rectangle to all longitudinal \((q,p)\) by cutoffs, keeping \(qp+C\) everywhere. Extend \(V\) using a \(q\) cutoff only, and use compact \(q,p\) cutoffs for \(B,F\). The extensions retain the differentiated orders of (3) globally. Their \(\partial_p\) derivatives retain the factor \(q\) on the order-\(\lambda\) term. A diagonal scalar on each transverse block changes only its phase, so \(C\) may be kept or removed. The comparison \(ih\partial_\sigma v=\mathscr H_{\rm mod}^w v\) is an exact global unitary. The dilation generator \((qp)^w/h\) gives a unitary group and the added real Weyl operators divided by \(h\) are bounded and strongly continuous on each finite \(\sigma\) interval. The interaction representation gives the unitary there by norm-convergent integrals and concatenation. It preserves the longitudinal Schwartz graph spaces on each finite interval. This follows by differentiating \(q,D_q\) graph norms under the dilation and using the uniform bounded differentiated compact symbols or the smooth bounded \(V(q)\). On finite intervals \(h\) is bounded away from zero. Iterating the bounded commutator identities for polynomial graph weights gives graph boundedness, first on Schwartz core and then by density. These arguments also apply in the direct sum of the fixed initial transverse blocks below the smaller normalized action threshold.

In this comparison evolution the exact commutator with \(p=hD_q\) gives
\[
 D_\sigma p=-2p+E_\sigma,\qquad \|E_\sigma\|\le C\lambda .
 \tag{4}
\]
Here \(D_\sigma\) is explicit derivative plus \(i[\mathscr H_{\rm mod}^w,\cdot]/h\). No Moyal error occurs in commutators with linear coordinates. Let \(\mathcal U_{\sigma,\sigma_0}\) denote the model unitary. Conjugating (4) and integrating gives the closed-operator identity
\[
 \mathcal U_{\sigma,\sigma_0}^*p_\sigma\mathcal U_{\sigma,\sigma_0}
       =e^{-2(\sigma-\sigma_0)}p_{\sigma_0}
                     +E_{\sigma,\sigma_0},\qquad
                 \|E_{\sigma,\sigma_0}\|\le C\lambda(\sigma).
 \tag{5}
\]
This follows first on the preserved momentum graph and then as a bounded difference by density. The exponential integral in (5) uses \(\lambda(r)=\lambda(\sigma)e^{(\sigma-r)/3}\).

Fix \(0<p_0<p_2<p_1\), inside the guard, and initially restrict to the exact spectral window \(|p_{\sigma_0}|\le p_0\). Then for all later \(\sigma\), \(\|p_\sigma v\|\le C\|v(\sigma_0)\|\). Also the norm of the sector \(|p_\sigma|\ge p_2\) of \(v\) is \(O(\lambda(\sigma))\|v(\sigma_0)\|\). For the latter apply (5) and the elementary separated spectral projection estimate. If one self-adjoint restriction has spectrum to the left of a reference value by at least \(d>0\), and another to the right by at least \(d\), the product of their projections has norm at most \(\|E_{\sigma,\sigma_0}\|/(2d)\). This follows by integrating the Sylvester identity between the decreasing semigroups on the two restrictions after subtracting their common reference value. Here apply it separately to the positive and negative high-momentum halves, with \(d\) a fixed fraction of \(p_2-p_0\). The unbounded half-line causes no difficulty because the corresponding semigroup is bounded by \(e^{-du}\) for \(u\ge0\), and one may first test the differentiated identity on operator-domain vectors.

For the position derivative write \(D_\sigma q=q+(qB_0+B_0q)/2+F_0\), where \(B_0\) is self-adjoint with norm \(O(\lambda)\) and \(F_0\) has norm \(O(\lambda^4)\). This is exact from (3), taking \(B_0=(\partial_p B)^w\) and \(F_0=(\partial_p F)^w\), since Weyl multiplication by \(q\) equals its symmetrized operator product. Fix \(\rho>0\) and \(\alpha\in(1,4/3)\). For sufficiently late absolute time, \(h^\alpha<\rho\). The bounded nonpositive position observable
\[
 \mathcal L_\sigma(q)=\log\frac{q^2+h^{2\alpha}}{q^2+\rho^2}
\]
has derivative expectation
\[
 \frac d{d\sigma}\langle v,\mathcal L_\sigma v\rangle
 =2\Big\langle v,\frac{\rho^2}{q^2+\rho^2}v\Big\rangle
 -2(1+\alpha)\Big\langle v,\frac{h^{2\alpha}}{q^2+h^{2\alpha}}v\Big\rangle
 +O\big(\lambda(1+|\log h|)+h^{4/3-\alpha}\big)\|v(\sigma_0)\|^2 .
 \tag{6}
\]
Indeed \(-\int_{h^{2\alpha}}^{\rho^2}(q^2+s)^{-1}ds\) is this logarithm. The explicit derivative of its lower endpoint gives \(-2\alpha h^{2\alpha}/(q^2+h^{2\alpha})\), and the \(2q^2\) term gives the displayed difference with coefficient 2. For the \(B_0\) part of \(D_\sigma q^2\), sandwich \(qB_0q+(q^2B_0+B_0q^2)/2\) between the two resolvents. Its norm is at most \(C\lambda/s\), using \(\|q(q^2+s)^{-1}\|\le(2\sqrt s)^{-1}\) and \(\|q^2(q^2+s)^{-1}\|\le1\). For the \(F_0\) terms \(qF_0+F_0q\) the bound is \(C\lambda^4 s^{-3/2}\). Integrating gives (6). The identities follow as differentiated forms on the preserved core and extend by these bounded estimates and density on each compact time interval. In the sharp reference momentum subspace one can use smooth compact Fourier profiles strictly inside its interval as the dense initial core, with the estimates uniform in that approximation.

The small-position contribution in (6) is \(O(h^{\alpha-1})\|v(\sigma_0)\|^2\). In one dimension the vector-valued Sobolev bound \(\|v\|_{L^\infty(q;\ell^2)}^2\le 2\|v\|\|D_qv\|\) follows by integrating the derivative of the squared norm. Apply (5) to bound it by \(C h^{-1}\|v(\sigma_0)\|^2\), and use the integral of \(h^{2\alpha}/(q^2+h^{2\alpha})\), which equals \(\pi h^\alpha\). All errors in (6) are integrable in \(\sigma\). Since \(\mathcal L_\sigma\le0\) at each strict reading, integration proves
\[
 \int_{\sigma_0}^\infty
     \Big\langle v(\sigma),\frac{\rho^2}{q^2+\rho^2}v(\sigma)\Big\rangle
                                                       d\sigma<\infty .
 \tag{7}
\]
Thus along some sequence tending to infinity the model norm in any fixed bounded position interval tends to zero. The model estimate uses the exact resolvent of multiplication by \(q^2\) and applies to strip widths smaller than \(h\).

## Transfer to the actual residual space

Use nested position and momentum cutoffs in the canonical chart. Take \(\chi_q=1\) near zero, compact in \(|q|<q_1\), and \(\chi_p=1\) on \(|p|\le p_2\), compact in \(|p|<p_1\). Choose these strictly inside the rectangle where the retained and model symbols agree. The initial reference momentum satisfies \(|p_{\sigma_0}|\le p_0<p_2\). Use a smooth diagonal transverse cutoff \(\chi_J\), compact in the smaller action guard and equal to one on all blocks retained at the reference time. Its derivative on those blocks is zero at every later time because the normalized actions decrease. Denote the product Weyl cutoff by \(M_\sigma=(\chi_q\chi_p)^w\chi_J\), with longitudinal Weyl parameter \(h\). Let \(W_\sigma\) denote the unitary from these model coordinates to the original physical representation, including the canonical isotopy and the transverse normal form. All comparisons below are on these fixed nested guards.

Take an arbitrary \(u_0\in\operatorname{ran}R_{h_0}\), put \(u(\sigma)=U(t,t_0)u_0\), and evolve \(v\) by the scalar model from any \(v_0\) in the exact reference momentum and transverse windows. The sesquilinear pairing
\[
        \langle u(\sigma),W_\sigma M_\sigma v(\sigma)\rangle
\]
is absolutely continuous on each finite strict interval. After multiplying the differentiated expression by \(ih\), its terms consist of the matched local scalar remainder and the material derivative of \(M_\sigma\) under the scalar comparison. More explicitly the matched remainder has the order
\[
 \|(A(t)h^2 W_\sigma-W_\sigma\mathscr H_{\rm mod}^w
                          -ih\partial_\sigma W_\sigma)M_\sigma\|
       \le C(h^{4/3}+h^2) ,
 \tag{8}
\]
when restricted to the reference transverse blocks. In (8) the factor \(h^2\) in the physical Hamiltonian follows from \(dt/d\sigma=h\). The \(\partial_\sigma W_\sigma\) term supplies all changes of time-dependent coordinates. The proof of (8) is the retained normal form and canonical Egorov calculation above. The extensions match on a strictly larger guard, so replacing one symbol by the other after multiplication by \(M_\sigma\) has arbitrary-order norm error by separated Weyl products. This holds with the fixed polynomial graph weights: in the longitudinal pair the full polynomial has only a finite Weyl product, and in the transverse pair the first compressed exponential cannot reach separated normalized windows without the factorial number of band steps of the finite normal-form estimate. The later exponentials have the smaller stated bounds. Using fixed extra guard layers also controls the differentiated connection. These estimates first give the pairing identity for graph trajectories and extend it to all \(u_0,v_0\) by density. At each fixed strict \(h\), the tested \(W_\sigma M_\sigma\) maps into the graph and all terms in its divided remainder are bounded on the indicated reference inputs.

The material derivative of the scalar cutoff is the sum of contributions from the \(q\)-transition and the \(p\)-transition, up to \(O(h^2)\) in norm in the longitudinal variables. This follows from the fixed-symbol Weyl commutator with the scalar generator divided by \(h\), and from the explicit derivatives of the cutoff, including \(-p\partial_p\) due to \(p=hD_q\). Its transverse derivative is zero on \(v\). The \(q\)-transition is separated from \(\delta=0\): \(|q|\) is bounded below there and \(q=\delta+O(\lambda)\) uniformly. Pull back via the canonical isotopy with a slightly larger guard, and insert a fixed smooth physical cubic-scale cutoff around the resulting transition set. Its norm on the residual trajectory is \(O(h^\nu)\|u_0\|\) for some \(\nu>0\) by the compact early-escape and regular-tube estimates, together with the finite cover of the transition support. The extra transverse normal-form unitaries preserve this fixed longitudinal and normalized action margin to arbitrary powers. More precisely these unitaries have a longitudinal cutoff commutator of size \(O(\lambda^2)\) and nested transition cutoffs as in the pinned finite normal form, and the transverse band-tail localization gives the same assertion in the action direction. The inserted cutoff can therefore be chosen supported away from the critical-arrival set. The omitted products have arbitrary-order norm errors. Uniformity in fixed \(J\) follows since the union of the phase-space supports over the compact action guard stays a positive distance from \(\delta=0\).

The \(p\)-transition is supported in \(|p|\ge p_2\), with \(p_2\) decreased slightly if necessary to leave a fixed margin above \(p_0\). Model solutions from the reference window have norm \(O(\lambda)\|v_0\|\) in that larger momentum transition by (5). Inserting a smooth multiplier of \(p\) that is one on the transition leaves arbitrary-order product error, so this part of the derivative pairing costs \(O(\lambda)\|u_0\|\|v_0\|\). It needs no local information about the actual residual state. All compact transition symbols have uniformly bounded derivatives; the model \(qp\) outside the compact and the \(V(q)\) row obey the relevant symbolic bounds because the transitioning symbols have compact support. Thus the two contributions, and (8) after division by \(h\), give
\[
 \left|\frac d{d\sigma}\langle u,W_\sigma M_\sigma v\rangle\right|
                 \le C(h^\nu+\lambda)\|u_0\|\|v_0\| .
 \tag{9}
\]
No limit of the actual residual vector was used to derive (9).

The pairing tends to zero on the subsequence of (7). Indeed the product cutoff \(M_\sigma\) equals its composition with a slightly larger fixed position cutoff up to an arbitrary power of \(h\), by separated longitudinal Weyl products. The larger position cutoff applied to the model tends to zero along this sequence. The physical trajectory has norm \(\|u_0\|\) and \(W_\sigma\) is unitary. Integrating (9) towards that subsequence proves
\[
 |\langle u_0,W_{\sigma_0}M_{\sigma_0}v_0\rangle|
 \le C(h_0^\nu+h_0^{1/3})\|u_0\|\|v_0\| .
 \tag{10}
\]
This estimate is uniform in the reference momentum and transverse windows. Although the subsequence can depend on the model datum, the integral bound is independent of that choice.

Every fixed compact test supported strictly inside the smaller canonical saddle guard can be tested against (10). To see this, take \(v_0\) to be a wave localized by that test and transported into the model variables, first applying smooth position and momentum plateaus and a smooth transverse action plateau in the nested margins. Then project to the exact reference momentum and transverse windows. The projections change the localized vector by an arbitrarily small power of \(h_0\). For momentum this follows directly from separated products with a smooth Fourier multiplier supported strictly inside the exact spectral interval. For transverse blocks it follows by the corresponding oscillator action separation. One direct proof of the latter outside the spectral interval is to divide the compact transverse symbol first by the scalar quadratic action minus the spectral value. The exact finite product with that quadratic and recursive division give arbitrary powers of \(h_0^{2/3}\) on a fixed separated action interval. Only \(O(h_0^{-2})\) transverse levels occur in a fixed normalized interval, and outside a larger fixed interval multiplication by any fixed power of the normalized transverse oscillator gives a bounded operator. Splitting first at a larger polynomially growing normalized spectral value, or using the reciprocal spectral-value improvement iteratively, yields arbitrary-power leakage outside the fixed margin. The same argument works before or after the bounded canonical and transverse transformations via their nested cutoff estimates. Thus the initial localized test equals \(W_{\sigma_0}M_{\sigma_0}v_0\) in norm up to \(O(h_0^N)\) times the unlocalized input norm for any fixed \(N\), with \(\|v_0\|\) bounded by that norm. Taking the supremum in (10) proves (1) on the compact saddle neighborhood.

## From the saddle to the complete compact test

At each point on the leading critical-arrival set in the bounded chart, its leading characteristic reaches the saddle neighborhood in instantaneous coordinates at some finite later logarithmic time. On its eventual outward branch this follows from the explicit flight-time formula and the stable derivatives \(E'=-2E\), \(J'=-2J/3\). For initial points preceding that branch use the initial regular compact part of the leading trajectory. Select a finite strict reading before \(c\) and a small initial neighborhood transported strictly into the smaller saddle guard. On that finite strict interval the cubic-scale compact transport proof applies to the larger tube and the exact transverse action readout. The terminal cutoff expectation on residual inputs tends to zero by the proven saddle estimate, and its pullback detects the initial neighborhood up to the compact transport error. A finite cover of the compact support of the test, together with the already proved compact exclusions away from the critical-arrival set, gives (1). The same holds for its coherent-state localization by bounded-symbol Gaussian comparison.

The conclusion excludes every bounded cubic-scale alternative in the covered ray charts. A nonzero residual space would consequently require escape of its probability beyond these phase-space windows. No global tightness at the cubic scale is assumed.

## Replay

The standard-library companion verifies the pinned sources. It checks the exact contraction estimate, both logarithmic resolvent coefficients and the simultaneous positive powers in the integrable errors. The local comparison and its transfer use the written estimates.

~~~sh
python ch39-radiation-four-standing-saddle-exclusion.py \
  --arrival ../radiation-four-standing-critical-arrival/README.md \
  --outward ../radiation-four-standing-quantum-outward-capture/README.md \
  --normal ../radiation-four-standing-cubic-normal-form/README.md
~~~
