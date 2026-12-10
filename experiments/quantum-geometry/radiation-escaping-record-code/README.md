# Coherent recovery from escaping radiation records

In the actual two-standing-mode model, the critical-source escaping packets and the exact outgoing boundary balance give a quantum information transfer result for a closed infinite-dimensional subspace. Every state in this subspace can be decoded from the coherent time-resolved outgoing record with a common, arbitrarily high heralded success probability. The same decoder preserves correlations with an independent reference system.

## Physical record of the coupled model

Fix a critical or precritical source \(s\) and a strictly postcritical target \(t\) in the first drift neighborhood. Let \(H\) be the bulk Hilbert space, \(V=V(t,s)\) its actual real forward contraction, and \(O:H\to K\) the outgoing record whose coordinates are \(B_{n,\sigma}(a)/\sqrt{g_o(a)}\), with \(K=L^2((\max(s,t_c),t);\ell^2(\mathbb N_0\times\{-1,1\}))\). The exact norm-loss theorem gives the operator identity
\[
 V^*V+O^*O=1.
\]
The polarization identity follows from the norm law for all fixed bulk inputs. Both maps are bounded and complex linear. The outgoing record retains the amplitudes with their phases. A measurement of only the coordinate probabilities would define a different information channel.

[Critical-source escaping packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Exact forward norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md)

## An infinite-dimensional radiation code

Fix \(0<\epsilon<1\) and one of the first-oscillator parity sectors. The actual packet result constructs an orthonormal sequence \(\psi_j\) there with \(\|V\psi_j\|\le C R_j^{-2/3}\) and \(R_j\to\infty\). For precritical sources the sequence is transported by the incoming unitary factor. Pass to a subsequence, preserving orthonormality, with
\[
 \|V\psi_j\|^2\le \epsilon^2 2^{-j},\qquad j=1,2,\ldots.
\]
Let \(E:\ell^2(\mathbb N)\to H\) be the isometric encoding \(E e_j=\psi_j\), where \(e_j\) is the standard basis. For every finite sum \(f=\sum_j f_j e_j\), triangle and Cauchy–Schwarz inequalities give
\[
 \|VEf\|\le\sum_j|f_j|\|V\psi_j\|
 \le \epsilon\|f\|.
\]
Continuity extends this bound to the completed code. Thus for \(A=OE\) and \(L=VE\),
\[
 A^*A=1-L^*L,\qquad (1-\epsilon^2)1\le A^*A\le1.
\tag{1}
\]
In particular the record images are linearly independent with a uniform lower frame bound, and the coherent radiation carries every code dimension. This estimate is simultaneous on the closed infinite-dimensional span. Small bulk norms of separate packets alone would not give a uniform bound on their superpositions without the summable subsequence selection.

The record range \(\operatorname{ran} A\) is closed by (1). Put \(p=1-\epsilon^2>0\), \(G=A^*A\), and define a bounded decoding filter
\[
 D=\sqrt p\,G^{-1}A^*:K\longrightarrow \ell^2(\mathbb N).
\tag{2}
\]
Positive bounded functional calculus gives \(DD^*=pG^{-1}\le1\). Consequently \(D^*D\le1\), and \(DA=\sqrt p\,1\). A successful outcome of this filter recovers every code vector exactly with the same squared probability \(p\). The physical radiation output may have norm smaller than one before the filter. The formula already accounts for that loss.

More concretely, use the flag space \(\mathbb C|\mathrm{fail}\rangle\) and the trace-preserving radiation-only channel on trace-class input states
\[
 \mathcal N(\rho)=A\rho A^*\oplus
             \operatorname{Tr}(L\rho L^*)|\mathrm{fail}\rangle\langle\mathrm{fail}|.
\]
It is completely positive and trace preserving, by the two Kraus branches and (1). For the second branch a Kraus family may be chosen using an orthonormal bulk basis, sending the bulk output to the single failure flag. The decoder first tests the outgoing block, applies the contraction \(D\), and reports success or failure. On success its trace-decreasing output equals \(p\rho\). The failure branch may prepare a fixed code state. This makes a trace-preserving decoded channel
\[
 \mathcal D\mathcal N(\rho)=p\rho+(1-p)\operatorname{Tr}(\rho)\tau,
\tag{3}
\]
where \(\tau\) is any fixed density operator on the logical code. For an arbitrary auxiliary Hilbert reference \(F\), extend the linear filters by the identity on \(F\). The same identity \((DA\otimes 1_F)=\sqrt p\,1\) holds, so the postselected success state is the original joint state including entanglement. For a joint density operator \(\omega\), the deterministic trace-norm discrepancy is at most \(2(1-p)=2\epsilon^2\), since the failure term is \(\tau\otimes\operatorname{Tr}_{\ell^2}\omega\) and two density operators have trace-norm distance at most two. Thus the trace-norm accuracy also holds uniformly when the input is entangled with an arbitrary reference.

The success probability can be sharpened for the selected code. For a single heralded decoder with input-independent exact success amplitude \(DA=\sqrt q\,1\), contraction implies \(q\|f\|^2\le\|Af\|^2\) for every \(f\). Hence \(q\le\inf\operatorname{spec}G\). Formula (2) with \(p=\inf\operatorname{spec}G\) attains the bound. This gives the optimal probability among such coherent single-filter recoveries. It also gives the same upper bound for any exact heralded quantum operation that succeeds at constant probability on all states: the success probability after receipt of the radiation cannot exceed its arrival probability \(\operatorname{Tr}(A\rho A^*)\).

## Time of record transfer

For source exactly \(t_c\), the escaping packet estimate holds at every fixed later target in the first drift interval, with the threshold radius depending on the target. Choose radii satisfying the summable subsequence condition for a chosen release time \(t_1>t_c\). For later \(t_2\), composition and positivity show that the bulk loss on this same code stays bounded by \(\epsilon^2\), and the early record is retained as a direct summand of the larger record space. Consequently the decoder based on the data up to \(t_1\) remains available at any later time in that interval. One can also arrange one infinite orthonormal sequence whose tails give codes for success probabilities tending to one at any countable decreasing family of release times approaching criticality: select each new radius large enough to meet the desired bounds simultaneously at the first finitely many times. Each time uses a sufficiently late tail of that sequence.

The result is an operational consequence of the actual truncated radiation generator and its physical time-stamped boundary records. It handles arbitrary logical quantum states and reference systems on the specified codes. It presumes coherent access to the record amplitudes and a quantum operation on their closed range. The construction does not establish that a finite detector can realize the filter, or that the full spacetime radiation field has the same record map.
