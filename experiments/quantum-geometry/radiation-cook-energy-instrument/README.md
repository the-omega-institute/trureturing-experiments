# Logarithmic energy bins and a coherent receiver in the Cook chart

A finite quantum receiver can recover the logarithmic energy probabilities of the part of a four-standing Cook input that escapes its coherent output. The receiver measures a fixed finite partition of logarithmic energy after the unresolved-duration evolution. It has a channel limit with a coherent low-energy block and energy-resolved classical flags. The limit also holds with a reference system, in diamond norm on each fixed finite input code.

## The measured instrument

Use the actual active Cook squeeze with the fixed raw coherent-state quantization, its radial cutoff margin, \(l=h^{-1/4}\), reference reading \(t_h\), and threshold \(s\). In its fixed chart let \(H_h\) be the positive normalized generator at \(t_h\), and write
\[
 L_h=l^{-1}\log H_h,\qquad L=\nu X-s,\qquad
 P=\mathbf 1_{\{L<0\}},
\]
where \(X\) is the longitudinal position and \(\nu>0\) is the active shape functional on the ray. The logarithm is defined by spectral calculus since \(H_h\) has zero kernel. Take reference readings in a fixed compact interior interval as in the active squeeze result. On any fixed duration interval, the exact evolution \(V_h(\tau)\) approaches its frozen comparison \(W_h(\tau)=e^{-i\tau H_h}\) strongly and uniformly in \(\tau\) on each fixed input. Every cumulative spectral projection of \(L_h\) approaches that of \(L\) strongly, including either convention at a finite endpoint, since \(L\) has no atoms in its spectral measures. [Active Cook squeeze](https://github.com/the-omega-institute/trureturing-experiments/blob/505fb50bb7d34aa68c9264d295fa50538c57b2fa/experiments/quantum-geometry/radiation-four-standing-active-cook-squeeze/README.md)

Fix an integrable compactly supported duration density \(b\ge0\), with \(\int b(\tau)\,d\tau=1\). Let
\[
 \Phi_h(\rho)=\int b(\tau)V_h(\tau)\rho V_h(\tau)^*\,d\tau
\]
on trace-class operators. Two properties of this random-duration state are
\[
 \|\Phi_h(\rho)-P\rho P\|_{\rm op}\to0,\qquad
 \|\Phi_h(\rho)-\Phi_h^W(\rho)\|_1\to0,                            \tag{1}
\]
where \(\Phi_h^W\) uses the frozen group. These are pointwise operator-norm and trace-norm limits on each fixed trace-class input, respectively. [Random-duration state](https://github.com/the-omega-institute/trureturing-experiments/blob/4ca1d836b14362ee8eb4f3b74c3ad520221e557c/experiments/quantum-geometry/radiation-cook-random-duration-state/README.md)

Choose pairwise disjoint consecutive intervals \(I_0,\ldots,I_m\) covering \(\mathbb R\), with finitely many fixed finite endpoints. Put \(R_{h,j}=\mathbf 1_{I_j}(L_h)\), \(R_j=\mathbf 1_{I_j}(L)\). The first measurement reads energy bins of the frozen reference observable \(L_h\) on the actual evolved state. Each bin has the Lüders update \(R_{h,j}\Phi_h(\rho)R_{h,j}\). Next the receiver uses one fixed finite-rank orthogonal projection \(E\), retaining the quantum operator in \(E\mathcal H\) and assigning the orthogonal block to a one-dimensional flag \(\mathbb C f_j\). The input and output are in the fixed Cook chart. The full channel has a separate block for each bin,
\[
 \begin{aligned}
 \mathcal M_h(\rho)&=\bigoplus_{j=0}^m\mathcal M_{h,j}(\rho),\\
 \mathcal M_{h,j}(\rho)
  &= E R_{h,j}\Phi_h(\rho)R_{h,j}E\\
  &\hspace{1em}\oplus
 \operatorname{Tr}[(1-E)R_{h,j}\Phi_h(\rho)R_{h,j}]
              |f_j\rangle\langle f_j| .
 \end{aligned}                                                    \tag{2}
\]
The bin and success/failure records are classical outcomes. The retained block permits later quantum measurements on \(E\mathcal H\). Each branch is completely positive and trace-nonincreasing, and their direct sum is trace preserving. The two projections \(E\) and \(R_{h,j}\) need not commute. The successive measurements in (2) specify their order.

## Exact limit with discrete energy records

For every trace-class \(\rho\), the channel (2) converges in trace norm to a channel with success blocks and flags
\[
 \begin{aligned}
 A_j(\rho)&=E R_jP\rho P R_j E,\\
 \mathcal M_j(\rho)&=A_j(\rho)
      \oplus\big(\operatorname{Tr}(R_j\rho)-\operatorname{Tr} A_j(\rho)\big)
                          |f_j\rangle\langle f_j| ,\\
 \mathcal M(\rho)&=\bigoplus_{j=0}^m\mathcal M_j(\rho).
 \end{aligned}                                                    \tag{3}
\]
In particular the \(j\)-th bin probability retains its entire initial limiting value \(\operatorname{Tr}(R_j\rho)\) for a density input. This includes bins strictly above the logarithmic threshold.

For the proof, the spectral projection convergence gives \(R_{h,j}\to R_j\) strongly. If \(T\) is trace class, then \(R_{h,j}T R_{h,j}\to R_j T R_j\) in trace norm by finite-rank approximation and the projection norm bound. Moreover \(W_h(\tau)\) commutes with \(R_{h,j}\) for every duration, and therefore
\[
 \operatorname{Tr}(R_{h,j}\Phi_h^W(\rho))
                         =\operatorname{Tr}(R_{h,j}\rho).
\]
Use the second assertion in (1) to replace the frozen state by the actual state in this trace. Strong projection convergence gives \(\operatorname{Tr}(R_{h,j}\rho)\to\operatorname{Tr}(R_j\rho)\). This proves bin probability convergence for arbitrary trace-class inputs.

For the quantum block, the first assertion in (1) bounds the operator-norm error of replacing \(\Phi_h(\rho)\) by \(P\rho P\) in its compression by \(E R_{h,j}\) and \(R_{h,j} E\). A compressed operator of rank at most \(\operatorname{rank} E\) has trace norm bounded by that rank times its operator norm. The previous trace-class approximation with \(T=P\rho P\) then proves trace norm convergence of the success block to \(A_j(\rho)\). The complementary flag is the bin trace minus the trace of the success block. There are finitely many bins, so the full direct sum converges in trace norm.

The limit is completely positive and trace preserving. In fact \(R_j\) commutes with \(P\), and \(R_jPEPR_j\le R_j\), so the flag effect \(R_j-R_jPEPR_j\) is positive. The sum of the effects of the success blocks and flags is \(\sum_j R_j=1\). These effects also describe the joint outcome probabilities.

## Finite input codes and reference states

Fix a finite-dimensional input subspace \(K\) of the full chart Hilbert space. The convergence in (3), with domain restricted to trace class on \(K\), is in diamond norm. To see this, choose an orthonormal basis \(e_a\), \(1\le a\le d=\dim K\). The map difference tends to zero in trace norm on every matrix unit \(|e_a\rangle\langle e_b|\). For any ancillary Hilbert space \(\mathcal R\), an input \(T\) on \(K\otimes\mathcal R\) decomposes as \(\sum_{a,b}|e_a\rangle\langle e_b|\otimes T_{ab}\), where \(\|T_{ab}\|_1\le\|T\|_1\). Therefore the trace-norm error of the amplified maps is at most
\[
 \|T\|_1\sum_{a,b=1}^d
   \|(\mathcal M_h-\mathcal M)(|e_a\rangle\langle e_b|)\|_1 .
\]
The final factor tends to zero independently of the ancillary dimension. For a joint density operator the \(j\)-th output quantum block in the limit has both system factors \(ER_jP\) and their adjoints applied with the identity on \(\mathcal R\). Its flag carries the unnormalized reference density
\[
 \operatorname{Tr}_{\mathcal H}
     \left[\big((R_j-R_j PEPR_j)\otimes 1_{\mathcal R}\big)T\right].
                                                               \tag{4}
\]
This operator is positive. For example one can insert the square root of the positive flag effect on both sides of \(T\) before taking the partial trace. It records correlations of the classical outcomes with the reference.

## A coherent lower bin and resolved upper bins

Take \(I_0=(-\infty,0)\) and let \(I_1,\ldots,I_m\) be a finite partition of \([0,\infty)\) into intervals. Suppose \(E\mathcal H\supset P K\), which is possible with fixed finite rank because \(K\) is finite-dimensional. The limit on \(K\) simplifies to
\[
 \mathcal M(\rho)=P\rho P\ \oplus\
        \bigoplus_{j=1}^m\operatorname{Tr}(R_j\rho)
                                             |f_j\rangle\langle f_j| .
                                                               \tag{5}
\]
Here the zero output blocks are omitted. The quantum block preserves the lower sector including its entanglement with a reference. Every upper bin has zero quantum success block, yet its classical probability can remain positive. In terms of the actual leading Cook oscillator product state \(\chi(X)\varphi(X_\perp)\), normalized in both factors, its upper bin \(j\) has probability
\[
                      \int_{\{\nu X-s\in I_j\}}|\chi(X)|^2\,dX .
\]
The same output limit applies to a norm-convergent family of input vectors in the chart, including the polynomial Cook profiles after removing scalar phases. Such a change of input changes the density operators by a quantity tending to zero in trace norm, and the channel maps are contractions.

For example choose two upper bins with nonempty interiors, and take orthogonal unit code states \(u_1,u_2\) supported in their respective \(X\)-intervals. Choose two orthogonal unit states \(p_1,p_2\) supported in the lower sector. All four vectors exist because an open \(X\)-interval defines an infinite-dimensional multiplication subspace. With \(K\) containing them and \(E\) containing \(PK\), the two upper inputs have perfectly distinguishable flags in the limiting instrument. Their output trace distance tends to \(2\), in the convention where the trace distance is the trace norm of the difference. In contrast their one-flag receiver outputs from the random-duration state without the energy measurement have trace distance tending to zero. The lower input \((p_1\otimes e_1+p_2\otimes e_2)/\sqrt2\) with orthonormal reference vectors \(e_1,e_2\) has limit the same pure joint quantum state in the lower bin. An upper input \((u_1\otimes e_1+u_2\otimes e_2)/\sqrt2\) has limit the two classical flags correlated with \(|e_1\rangle\langle e_1|/2\) and \(|e_2\rangle\langle e_2|/2\). These limits quantify the information preserved by the specified readout.

The result uses a fixed finite partition and a fixed finite receiver on the stated input code. It requires the random-duration density and the comparison to the frozen logarithmic observable. Pointwise weak limits at single durations and convergence of arbitrary, uncoarsened logarithmic spectral distributions in total variation remain open for the actual family.

## Replay

The standard-library script pins the two predecessor proofs. It implements an exact finite integer-frequency model with an unresolved full-period duration. The finite upper sector spreads each upper code state over many distinct frequencies in its bin, while the low block retains its coherence. The replay evaluates the entire instrument with a reference, including coherent lower outputs, distinct upper flags, and the mixed-code statistics. Equations (1)–(5) establish the asymptotic channel for the actual Cook squeeze.

~~~sh
python3 -B ch39-radiation-cook-energy-instrument.py
~~~

Use the optional source-file arguments for the two pinned proofs outside the sibling experiment layout.
