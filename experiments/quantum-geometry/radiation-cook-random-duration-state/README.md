# Random-duration state limit in the four-standing Cook chart

Averaging the evolved density operator over an unresolved duration gives a different measurement from averaging the propagator. In the four-standing Cook chart, the density operator after averaging converges in every Schatten norm of order greater than one to compression by the lower half-space projection. The trace escaping that projection is exactly the trace-norm defect. For any density input with positive upper-sector weight, the entropy of its averaged state diverges. A receiver with a fixed finite output subspace obtains the compressed operation with an explicit failure flag.

## Uniform propagation comparison

Use the exact completed coherent-state Hamiltonian of the active Cook squeeze with its cutoff margin, longitudinal width \(l=h^{-1/4}\), and the center and shape functional of that construction. Fix the logarithmic threshold \(s\), and set \(P=\mathbf 1_{\{\nu X<s\}}\). Write \(V_h(\tau)\) for its rescaled propagator at duration \(\tau\) in this fixed chart and \(H_h\) for the normalized generator frozen at the reference reading. The time-independent comparison group is \(W_h(\tau)=e^{-i\tau H_h}\). The following properties hold for every fixed input, on any fixed compact duration interval:

- \(V_h-W_h\) converges strongly to zero uniformly in duration.
- On \(P\mathcal H\), both \(W_h\) and \(V_h\) converge strongly and uniformly to the identity.
- For each \(u\in(1-P)\mathcal H\) and fixed test vector \(w\), \(\langle w,W_h(\tau)u\rangle\) converges to zero in local \(L^2(d\tau)\).
- For every compactly supported integrable scalar weight \(b\), \(\int b(\tau)W_h(\tau)u\,d\tau\) converges in norm to zero for \(u\in(1-P)\mathcal H\).

These are the frozen comparison, spectral step and duration estimates of the active Cook squeeze. The first two estimates also hold along any sequence of reference readings in a compact interior interval. [Active Cook squeeze](https://github.com/the-omega-institute/trureturing-experiments/blob/505fb50bb7d34aa68c9264d295fa50538c57b2fa/experiments/quantum-geometry/radiation-four-standing-active-cook-squeeze/README.md)

Let \(b\ge0\) be compactly supported in duration, with \(\int b=1\). For trace-class \(\rho\) define
\[
       \Phi_h(\rho)=\int b(\tau)V_h(\tau)\rho V_h(\tau)^*\,d\tau.
\]
The trace-class Bochner integral defines a completely positive trace-preserving map. The analogous \(\Phi_h^W\) using \(W_h\) differs from it by a quantity tending to zero in trace norm for each fixed \(\rho\). For rank-one input this follows by expanding the difference of the two evolved outer products and using the first uniform comparison on both vectors. For general input use finite-rank approximation and the trace-norm contraction of both averages.

## The trace defect and entropy

For a unit vector \(v=p+u\) put \(p=Pv\) and \(u=(1-P)v\). In the frozen average, the low component tends in trace norm to \(|p\rangle\langle p|\) by uniform convergence on that vector. The two cross terms tend to zero in trace norm. To check one of them, replace \(W_h(\tau)p\) by \(p\) uniformly, and then apply strong convergence of the average of \(W_h(\tau)u\). The upper contribution is the positive operator
\[
     B_h(u)=\int b(\tau)|W_h(\tau)u\rangle\langle W_h(\tau)u|\,d\tau .
\]
It has trace \(\|u\|^2\). By the group law its Hilbert–Schmidt norm squared equals
\[
  \operatorname{Tr} B_h(u)^2 =
    \int\!\!\int b(\tau)b(\sigma)
            |\langle u,W_h(\tau-\sigma)u\rangle|^2\,d\tau\,d\sigma.
\]
Equivalently this integrates the squared matrix element against \(b*\widetilde b\), with \(\widetilde b(\tau)=b(-\tau)\). This convolution is integrable and compactly supported, and the squared matrix elements are uniformly bounded. Approximate the convolution in \(L^1\) by bounded functions and apply local \(L^2\) convergence of the matrix element. The integral tends to zero. This estimate uses coherence between two distinct durations of the same propagator. It holds for duration laws with an integrable density even when that density is unbounded.

It follows that \(\Phi_h(|v\rangle\langle v|)=|p\rangle\langle p|+B_h(u)+o_1(1)\), where the error tends to zero in trace norm. Linearity and polarization give the Schatten convergence on finite-rank inputs. Trace-norm contraction and finite-rank approximation then give, for every trace-class \(\rho\),
\[
               \|\Phi_h(\rho)-P\rho P\|_{\mathcal S_q}\longrightarrow0
                              \qquad (1<q\le\infty).
\]
Here \(q=\infty\) is the operator norm. For instance from operator-norm convergence and bounded trace norm one has \(\|A\|_q^q\le\|A\|^{q-1}\|A\|_1\). For positive \(\rho\) the exact trace-norm distance satisfies
\[
               \lim_h\|\Phi_h(\rho)-P\rho P\|_1
                    =\operatorname{Tr}((1-P)\rho).
\]
For finite positive rank this follows from the sum of the positive upper contributions and the vanishing trace-norm error. Approximation by positive finite-rank spectral sums proves it for arbitrary positive \(\rho\). In particular the purity of a density input tends to \(\operatorname{Tr}((P\rho P)^2)\). For a pure input this is \(\|Pv\|^4\), even though the integral trace is always one.

For a pure input with \(p_0=\|Pv\|^2<1\), operator-norm convergence to \(|Pv\rangle\langle Pv|\) implies that the largest eigenvalue tends to \(p_0\), and the second eigenvalue tends to zero. If \(\lambda_{h,j}\) are the decreasing eigenvalues of the averaged state, the entropy obeys
\[
 S(\Phi_h(|v\rangle\langle v|))
     \ge (1-\lambda_{h,1})\log(1/\lambda_{h,2})\longrightarrow +\infty .
\]
The bound sums the entropy over indices \(j\ge2\). An exactly vanishing \(\lambda_{h,2}\) is impossible at late enough \(h\), since the total weight off the first eigenvector tends to \(1-p_0>0\). The limiting pure-input purity and entropy quantify different features of the same escaping upper weight.

More generally, let \(p_0=\operatorname{Tr}(P\rho)<1\). Operator-norm convergence implies that each decreasing eigenvalue of \(\Phi_h(\rho)\) converges to the corresponding decreasing eigenvalue of \(P\rho P\), by the min-max characterization. For fixed \(M\), the sum of the first \(M\) eigenvalues of the average thus converges to a value at most \(p_0\). The entropy on the remaining eigenvalues is bounded below by their total mass times \(\log(1/\lambda_{h,M+1})\). The limiting \((M+1)\)-st eigenvalue of the compression is at most \(p_0/(M+1)\). Taking the lower limit at fixed \(M\) and then letting \(M\) increase gives infinite entropy in the limit whenever \(p_0<1\). This argument allows the entropy at a finite \(h\) itself to be infinite.

## The operation seen by a finite receiver

Let \(E\) be a finite-rank output projection. The receiver records the output projected to \(E\) and maps its orthogonal complement to a one-dimensional flag \(|f\rangle\). It implements
\[
 \Psi_h(\rho)=E\Phi_h(\rho)E
            \oplus \operatorname{Tr}[(1-E)\Phi_h(\rho)]\,|f\rangle\langle f|.
\]
The limit on every fixed input is trace norm convergence to
\[
   \Psi(\rho)=EP\rho PE
              \oplus\big(\operatorname{Tr}\rho-\operatorname{Tr}(EP\rho PE)\big)
                   |f\rangle\langle f| .
\]
In finite output rank the trace norm of the successful block is at most the rank times its operator norm. Trace preservation identifies the flag coefficient. For a finite-dimensional input code the convergence is in diamond norm. With a fixed basis of the code, the map difference converges in trace norm on every matrix unit. A trace-class operator on the code and an auxiliary space decomposes into these finitely many matrix units tensored with trace-class compressions, each of norm at most the input trace norm. The sum of the finitely many matrix-unit errors bounds the amplified trace-norm error uniformly in the auxiliary dimension. If the receiver subspace includes \(P\) of every code vector, its success mass is exactly the lower-sector mass and preserves the lower-sector coherences, including coherences with a reference system. The erased trace on the flag is the missing upper-sector mass.

This is a channel for a specified random-duration readout. Weak cancellation at each individual nonzero duration in the exact Cook family remains open.

## Replay

The standard-library companion checks the pinned Cook source and exact finite spectral examples. In these examples integer frequencies are orthogonal under a uniform full-period duration. The low block retains its coherence, the upper diagonal retains its mass while its purity decreases, and the finite receiver records that mass on the flag. A point-mass duration at the same period has no such averaging.

~~~sh
python3 ch39-radiation-cook-random-duration-state.py
~~~

Use `--source PATH` if the pinned source is outside the sibling directory.
