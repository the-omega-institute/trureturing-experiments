# Singular values of the positive lower-shift coupled radiation evolution

The actual two-standing-mode model has a compact propagation operator at every sufficiently small fixed positive imaginary shift and strictly positive elapsed analytic time. There is an explicit exponential bound in singular-value index which is uniform in the total-occupation cutoff. The estimate gives all Schatten classes and a quantitative rank bound. The real-time limit has essential norm one on the postcritical mixed-orbit interval, so there the lower-shift convergence is strong on individual input vectors and is separated from operator-norm convergence by an error of at least one.

## Actual model and finite occupation volumes

Use the analytic increasing time and scalar phase of the [coupled positive-drift construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md). In the physical Fock representation the Hilbert space is \(\ell^2(\mathbb N_0^2)\), \(W=1+N_1+N_2\), and its finite total-occupation projection is \(P_M\). On the compact drift interval the lower analytic shift of the actual generator has decomposition
\[
 A(t-i\delta)=C_\delta(t)-i\delta D_\delta(t),\qquad
 D_\delta(t)\ge c W^2
\]
in the weighted form sense, for a common \(c>0\) and all sufficiently small \(\delta>0\). The real and imaginary parts include the scalar phase and all cubic and quartic coupling and ordering terms. This is equation (11) of the pinned drift result. Its fixed-shift finite evolutions, with zero padding on the exterior, converge strongly at every ordered target to the variational evolution \(U_\delta(t,s)\). The real phase introduced in the drift construction has unit modulus on the real axis. All shifted bounds below use this specified scalar phase and analytic time.

For a fixed finite section, let \(Y(t)\) be the matrix of solutions starting from any orthonormal \(k\)-tuple in its range, with \(k\le \operatorname{rank} P_M\). The columns satisfy the equation \(Y'=(-iC_{\delta,M}-\delta D_{\delta,M})Y\). The finite fundamental matrix is invertible, so the Gram matrix \(G(t)=Y(t)^*Y(t)\) is strictly positive. Put \(Q(t)=Y(t)G(t)^{-1/2}\), an isometry from \(\mathbb C^k\) into the section. Jacobi's determinant identity and cyclicity yield
\[
 \frac{d}{dt}\log\det G(t)
 =-2\delta\operatorname{tr}(Q(t)^*D_{\delta,M}(t)Q(t))
 \le-2c\delta\sum_{j=1}^k\lambda_j .
 \tag{1}
\]
Here \(\lambda_j\) are the increasing eigenvalues of \(W^2\), counted with multiplicity. The inequality follows by writing \(\operatorname{tr}(Q^*W_M^2Q)\) as \(\sum_j\lambda_j a_j\) where \(0\le a_j\le1\) and \(\sum a_j=k\). Its minimum is the sum of the first \(k\) eigenvalues.

For the two-oscillator total occupation, the value \(m^2\) occurs \(m\) times for each \(m\ge1\). Set \(T_m=m(m+1)/2\) and uniquely write \(k=T_{m-1}+r\), \(1\le r\le m\). Exactly
\[
 \sum_{j=1}^k\lambda_j
 = \sum_{l=1}^{m-1}l^3+r m^2
 = T_{m-1}^2+r m^2
 = k^2+r(m-r)\ge k^2 .
 \tag{2}
\]
The section contains each of these eigenvalues whenever it contains at least \(k\) states. Integrating (1) from \(s\) with \(G(s)=1\) gives
\[
 \det G(t)\le \exp[-2c\delta(t-s)(k^2+r(m-r))].
 \tag{3}
\]
This estimate involves no commutation assumption on the Hamiltonian and the damping. It is a bound on the volume of any evolved orthonormal \(k\)-tuple.

## Infinite-dimensional propagation and rank

For any fixed Hilbert orthonormal tuple, its finite projections converge strongly, and their Gram matrices converge to the identity. These projected tuples can be orthonormalized by their inverse Gram square roots for sufficiently large \(M\), and the resulting tuples converge to the original ones. The uniform contraction bounds and the established strong convergence of the positive-shift finite propagators imply convergence of every output Gram entry. Thus (3) holds for \(Y(t)\) formed by applying the infinite-dimensional \(U_\delta(t,s)\) to any orthonormal tuple.

To obtain compactness without presupposing it, let \(E_a\) be the spectral projection of \(U_\delta^* U_\delta\) onto \((a^2,\infty)\), with \(a>0\). If its rank is at least \(k\), choose a \(k\)-tuple there. The output Gram has every eigenvalue greater than \(a^2\) by the spectral theorem and finite-dimensional compactness of the unit sphere. Its determinant exceeds \(a^{2k}\). By (3), rank at least \(k\) therefore requires
\[
 a<\exp[-c\delta(t-s)(k+r(m-r)/k)].
\]
For strictly positive elapsed time and shift this bounds the rank of every \(E_a\). In particular \(U_\delta E_a\) is finite rank and \(\|U_\delta-U_\delta E_a\|\le a\). Taking \(a\downarrow0\) proves compactness. The same bound with spectral thresholds approaching the \(k\)-th singular value gives
\[
 \boxed{s_k(U_\delta(t,s))\le
  \exp[-c\delta(t-s)(k+r(m-r)/k)]
  \le e^{-c\delta(t-s)k}.}
 \tag{4}
\]
In particular, for \(p>0\), including the quasi-norm classes when \(p<1\),
\[
 \sum_{k\ge1}s_k^p\le\frac1{e^{pc\delta(t-s)}-1}.
 \tag{5}
\]
For \(0<a<1\) the number of singular values strictly exceeding \(a\) is bounded by \(\log(1/a)/(c\delta(t-s))\). Equivalently the operator has an approximation of rank at most \(\lceil\log(1/a)/(c\delta(t-s))\rceil\) with operator-norm error at most \(a\). The index exponent has the correct linear order for the coercivity hypothesis itself. In the commuting comparison \(C_\delta=0\), \(D_\delta=c W^2\), the singular value at index \(k=T_{m-1}+r\) is \(e^{-c\delta(t-s)m^2}\), with \(m^2/k\to2\). No actual-model lower singular-value estimate at fixed shift is needed for (4).

## Schatten convergence of the fixed-shift occupation sections

Fix a positive shift and a strictly positive elapsed time. The zero-padded finite evolutions converge in operator norm as the occupation cutoff increases, and in each Schatten class. The uniform singular-value bound alone does not prove norm convergence from strong convergence. We also control the initial and final occupation tails.

On each finite section let (u_M) solve the shifted equation and set (E(t)=|Wu_M(t)|^2). The finite-occupation product rule, with the section projection commuting with (W), gives
[
 E'=langle u_M,i[C_{delta,M},W^2]u_M
angle
       -deltalangle u_M,{D_{delta,M},W^2}u_M
angle ,
]
where ({D,W^2}=DW^2+W^2D=2WDW+[W,[W,D]]). Both (C_{delta,M}) and (D_{delta,M}) have a fixed Hermite band and entries bounded by (C w_alpha^2), with (w_alpha=1+n_1+n_2), uniformly on the compact time interval. On the band, (w_alpha,w_eta) are comparable and their difference is bounded. Hence the entries of ([W,[W,D_{delta,M}]]) are bounded by (C w_alpha^2), and those of (i[C_{delta,M},W^2]) by (C w_alpha^3). The row and column sums of the corresponding weighted conjugations are uniformly bounded, because the band is fixed. Therefore
[
 egin{split}
 |langle u_M,[W,[W,D_{delta,M}]]u_M
angle|
    &le C|Wu_M|^2,\
 |langle u_M,i[C_{delta,M},W^2]u_M
angle|
    &le C|W^{3/2}u_M|^2 .
 end{split}
]
Coercivity gives (langle Wu_M,D_{delta,M}Wu_M
anglege c|W^2u_M|^2). The spectral scalar inequality
(|W^{3/2}u_M|^2leeta|W^2u_M|^2+(4eta)^{-1}|Wu_M|^2)
then proves (E'(t)le B_delta E(t)) with (B_deltage0) finite and independent of (M), by choosing (eta) sufficiently small at the fixed shift. The unweighted norm identity gives
(2cdeltaint_s^t E(v)dvle|u_M(s)|^2).
At some (v) between (s) and ((s+t)/2) one thus has
(E(v)le|u_M(s)|^2/(cdelta(t-s))).
Propagation of this energy estimate from (v) to (t) gives
[
 |W U_{delta,M}(t,s)|
       le K=left(rac{e^{B_delta(t-s)}}{cdelta(t-s)}
ight)^{1/2}.
 	ag{5a}
]
The time-reversed finite adjoint evolution has real generator (-C_{delta,M}(t+s-r)) and damping (D_{delta,M}(t+s-r)), so the same estimates give (|W U_{delta,M}(t,s)^*|le K), increasing (B_delta) if necessary. These statements use the retained solution with zero padding. A possible identity extension outside the section would not satisfy them.

For the occupation projection (P_L), both end tails now obey
[
 |(1-P_L) U_{delta,M}|+|U_{delta,M}(1-P_L)|
       le 2K/(L+2).
 	ag{5b}
]
The same estimates pass to (U_delta) by the known strong convergence, applied to each fixed input and each of the bounded operators formed with the projections. For any fixed (L), strong convergence implies norm convergence of (P_L U_{delta,M}P_L) to (P_L U_delta P_L) on the finite-dimensional range. Together with the two tail estimates this proves
(|U_{delta,M}-U_delta|	o0).
Finally the singular-value addition inequality for compact operators gives
[
 s_{2k-1}(U_{delta,M}-U_delta)
   le s_k(U_{delta,M})+s_k(U_delta)
   le 2e^{-cdelta(t-s)k}.
]
Each singular value of the difference tends to zero by its operator-norm convergence. Dominated convergence of the summable exponential majorant, using monotonicity between the displayed indices, proves (sum_{jge1}s_j(U_{delta,M}-U_delta)^p	o0) for every (p>0). The bound (5a) is allowed to grow as the shift tends to zero. The fixed-shift approximation therefore has a distinct limit regime from the real boundary.

## The real boundary

At fixed real ordered pairs in the [mixed elliptic ray interval](https://github.com/the-omega-institute/trureturing-experiments/blob/c38dbbe828e81813aae4d1367f0684f153d716e3/experiments/quantum-geometry/radiation-first-plane-trapping/README.md) with \(s<t\), the constructed weak-null normalized beam sequence has \(\|V(t,s)\psi_j\|\to1\). Consequently \(\|V(t,s)\|_{\mathrm{ess}}=1\). By compactness of the positive-shift operators and the defining infimum over compact perturbations,
\[
 \boxed{\|U_\delta(t,s)-V(t,s)\|\ge1.}
 \tag{6}
\]
The [all-target real limit](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) nevertheless gives \(U_\delta(t,s)\psi\to V(t,s)\psi\) in Hilbert norm for every fixed \(\psi\) as \(\delta\downarrow0\). The estimate (6) measures a genuine uniform obstruction on the same infinite-dimensional radiation model, including the interaction. No uniform-in-shift finite-rank assertion follows from (5).

## Replay

The companion Python script verifies (2) exactly through total occupation 127 and checks (3) and (4) on finite, time-dependent, noncommuting matrices with the two-oscillator occupation multiplicities and a positive damping form. It also checks the commuting comparison and (5). A separate banded seven-shell fixture checks the two-sided tail inequality and singular-value inequality for zero-padded section differences. The fixture checks the volume argument and index counting. The applicability to the actual radiation generator follows from its pinned analytic drift and strong finite-section construction as used above.
