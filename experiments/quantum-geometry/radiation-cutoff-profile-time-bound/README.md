# Time bounds for the quadratic cutoff-shift record spectrum

The bounded quadratic shift profiles of the coupled radiation model are Laplace transforms of a common positive operator-valued measure on the outgoing record space at each strict terminal reading. The actual positive time derivative of the finite Hamiltonians bounds the first moment of every such measure by a multiplication operator in the physical record time. In particular late outgoing records necessarily have residual normalized energy near zero. This gives an operator-norm obstruction to uniform damping of the entire time-resolved record space, even if every individual record has no zero-energy atom.

[Actual coupled drift](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md) · [Finite-cutoff records](https://github.com/the-omega-institute/trureturing-experiments/blob/90700485f6c3e661add12e1b6daa43641fbce8c0/experiments/quantum-geometry/radiation-finite-cutoff-records/README.md) · [Bounded quadratic profiles](https://github.com/the-omega-institute/trureturing-experiments/blob/db3a05c74a31bbe8ff3b50544ce4ab05907964e2/experiments/quantum-geometry/radiation-cutoff-shift-profile/README.md)

## Finite energy identity with source jumps

Use a compact strictly postcritical interval \([a,b]\) in the actual increasing analytic drift time. Write \(H_M(t)=P_M A(t)P_M/(M+1)^2\), extended by zero on the exterior, and \(W=1+N_1+N_2\). The positive derivative certificate and the fixed-band coefficient bounds give, with constants \(c,C_0,C_1>0\) independent of \(M,t\),
\[
 \frac{cP_M W^2}{(M+1)^2}\le H_M'(t)\le
 \frac{C_1P_M W^2}{(M+1)^2},\qquad
 |\langle v,H_M(t)v\rangle|\le
 \frac{C_0\|WP_Mv\|^2}{(M+1)^2}.
 \tag{1}
\]
In particular both \(H_M,H_M'\) are uniformly bounded, and both converge strongly to zero at each fixed time because their actions on every fixed finite Hermite vector are \(O((M+1)^{-2})\). Equations (1) use the actual time-discounted polynomial including the scalar term.

Let \(\mathcal R_o(a,b)\) be the physical outgoing Hilbert space, with all shorter time records zero extended. Choose a finite sum of homogeneous records \(z=\sum_{j=1}^m O_{b,s_j}x_j\), where \(a\le s_j\le b\). Define the finite and real bulk paths
\[
 y_M(t)=\sum_{s_j\le t}U_M(t,s_j)x_j,\qquad
 y(t)=\sum_{s_j\le t}V(t,s_j)x_j .
\]
Here \(U_M\) are the identity-extended real unitary sections. They are exact homogeneous solutions between the finitely many source times, with jump by the same fixed Hilbert vector there. Equal source times may be combined. Both paths have a common bound \(\sum_j\|x_j\|\). For every \(t\), weak convergence gives \(y_M(t)\rightharpoonup y(t)\). The cross-interval transported residual Gram limit at terminal \(t\) gives
\[
 \|y_M(t)-y(t)\|^2\longrightarrow
             \|\mathbf1_{(a,t)}z\|_{\mathcal R_o(a,b)}^2 .            \tag{2}
\]
Indeed \(O_{t,s_j}x_j\) is exactly the restriction of \(O_{b,s_j}x_j\) to the earlier interval by chronological restart, and all cross terms are the physical Gram limits.

Set \(e_M(t)=\langle y_M(t),H_M(t)y_M(t)\rangle\). Between sources the finite equation gives the exact energy derivative
\[
 e'_M(t)=\langle y_M(t),H'_M(t)y_M(t)\rangle\ge0 .
\]
The contribution of the Hamiltonian to differentiation of the two state factors cancels because the generator and its normalized version commute at this same time. Exterior components are constant and the generator is zero there. At the \(j\)-th source time the jump of \(e_M\) has magnitude bounded by
\[
 2\|H_M(s_j)x_j\|\,\|y_M(s_j-)\|+
                      |\langle x_j,H_M(s_j)x_j\rangle|=o_M(1).
\]
This estimate includes the initial source at \(a\) by taking the preceding path zero. We may therefore integrate over the entire real time interval and discard finitely many vanishing jumps when taking a cutoff limit.

Because \(H'_M(t)\) is bounded and converges strongly to zero on the fixed vector \(y(t)\), its quadratic form on \(y_M(t)\) differs from that on \(y_M(t)-y(t)\) by a term tending pointwise to zero. All terms are uniformly bounded in time and \(M\). Using (1), (2) and the bounded convergence theorem on the finite interval yields
\[
 \limsup_{M\to\infty} e_M(b)
       \le C_1\int_a^b\|\mathbf1_{(a,t)}z\|^2\,dt
       = C_1\int_a^b(b-r)\|z(r)\|^2\,dr .                     \tag{3}
\]
The equality uses Fubini on the nonnegative integrand. In the normalized weight, \(\|WP_M\|\le M+1\), which accounts for the same constant \(C_1\).

## The terminal record moment

At the terminal \(b\), let \(J_M^b\) be the physical outgoing residual representation. It is contractive and reconstructs every homogeneous terminal residual in norm, hence also the above finite sum:
\[
 \|J_M^b z-[y_M(b)-y(b)]\|\longrightarrow0 .
\]
The bounded quadratic profiles construct a positive unital map on the terminal record space as a subsequential weak operator limit of the compressed continuous spectral functions of \(H_M(b)\). Its corresponding positive operator-valued measure is denoted \(\mathsf P_b\), supported on \([0,C]\) for one fixed \(C\) bounding \(\|H_M(b)\|\). Define its first moment
\[
 B_b=\int_{[0,C]} e\,d\mathsf P_b(e).
\]
As \(H_M(b)\to0\) strongly and the residual reconstruction has bounded norms, the energy \(e_M(b)\) tends to \(\langle z,B_b z\rangle\) along that subsequence. The span of the fixed-terminal homogeneous records is dense by the actual forced outgoing reachability. Thus (3) extends by continuity to every \(z\in\mathcal R_o(a,b)\) and gives the operator inequality
\[
 \boxed{\displaystyle
 0\le B_b\le C_1\,{\cal M}_{b-r},}                         \tag{4}
\]
where \({\cal M}_{b-r}\) means multiplication of each time-resolved channel by the nonnegative time remaining until \(b\). This inequality holds for every admissible subsequential spectrum, independently of the particular residual reconstruction.

For a late record \(z\) supported in \(b-\epsilon<r<b\), its scalar spectral measure \(\mu_z(B)=\langle z,\mathsf P_b(B)z\rangle\) has mass \(\|z\|^2\) and first moment at most \(C_1\epsilon\|z\|^2\). Consequently, for \(\eta>0\),
\[
 \mu_z([\eta,C])\le\frac{C_1\epsilon}{\eta}\|z\|^2 .
\]
Jensen's inequality applied to the normalized positive scalar measure gives the quantitative lower bound, for every finite \(\lambda\ge0\),
\[
 \boxed{\displaystyle
 \left\langle z,L_b(\lambda)z\right\rangle
     \ge e^{-2\lambda C_1\epsilon}\|z\|^2,\qquad
 L_b(\lambda)=\int e^{-2\lambda e}\,d\mathsf P_b(e).}        \tag{5}
\]
For zero input the bound is immediate. The operator is a positive contraction. For every \(\epsilon>0\) sufficiently small, the late record time interval has an infinite-dimensional Hilbert space, even if one fixes one channel. Selecting orthonormal unit records with supports in a sequence of intervals shrinking to \(b\) gives expectation tending to one in (5). Such vectors are weak-null, so subtracting any compact operator cannot lower this asymptotic expectation. Therefore
\[
 \boxed{\|L_b(\lambda)\|_{\rm ess}=\|L_b(\lambda)\|=1
               \quad(0\le\lambda<\infty).}                 \tag{6}
\]
In fact its essential spectrum contains \(1\), by the weak-null approximate eigenvector criterion for a self-adjoint contraction. Indeed \((1-L_b)^2\le1-L_b\) and the expectations tend to one. The strong limit of these positive decreasing Laplace operators, as \(\lambda\to\infty\), is \(\mathsf P_b(\{0\})\), by the scalar measure convergence and the same contraction inequality applied to their difference. Even if that atom vanishes, (6) precludes convergence to zero in operator norm. This assertion concerns a fixed subsequential quadratic-scale profile. It requires no interchange with the larger diagonal shift regime.

## Chronological moment comparison

For any fixed intermediate terminal \(r\in(a,b)\), one may extract a common subsequence for the continuous spectral functions compressed by \(J_M^r\) and \(J_M^b\). On the earlier record space, identified as zero-extended records supported in \((a,r)\), the exact interval residual identity and density give
\[
 \|U_M(b,r) J_M^r z-J_M^b z\|\longrightarrow0 .
\]
For a homogeneous earlier record this is the exact finite transport of the interval residual compared with its two norm reconstructions. Extend from their dense span by the unitary and contractive bounds. For \(v_M(t)=U_M(t,r)J_M^r z\), set \(F_M(t)=\langle v_M(t),H_M(t)v_M(t)\rangle\). The exact finite energy derivative and (1) imply
\[
 F'_M(t)\ge (c/C_0)|F_M(t)|\ge(c/C_0)F_M(t),
 \qquad F'_M(t)\le C_1\|J_M^r z\|^2 .
\]
The exterior component again has zero energy. Integrating these inequalities and passing to the common subsequence at the two endpoints gives, for every earlier record \(z\),
\[
 e^{(c/C_0)(b-r)}\langle z,B_rz\rangle
       \le \langle z,B_bz\rangle
       \le \langle z,B_rz\rangle+C_1(b-r)\|z\|^2 .         \tag{7}
\]
Here the terminal \(B_b\) form is evaluated on the embedded earlier record. This gives compatible first-moment inequalities at all chosen terminals, and the bounded scalar matrix entries allow simultaneous extraction for any countable family of terminals.

The late-record bound (4) constrains the possible spectrum at the zero-energy edge. It leaves the weight of the exact zero-energy atom and uniqueness of the full sequence of record spectra open.

## Replay

The finite replay uses time-dependent noncommuting matrices with a positive derivative and source jumps, and a moving-record finite model with normalized energies proportional to record age. It checks the energy derivative, jump contributions, the chronological first-moment comparisons and the late-record Laplace bounds, including an arbitrarily late zero-energy approximant. The infinite-dimensional bounds (4)–(7) follow from the actual positive drift, residual Gram limits and the bounded quadratic profile construction.
