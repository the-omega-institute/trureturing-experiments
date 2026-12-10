# Spectral profiles at the quadratic occupation-shift scale

The actual coupled radiation hard occupation sections are unitary on the real time axis and have the physical contraction as their joint weak limit. Positive lower time shifts with a sufficiently large cutoff-shift product give strong convergence, while shifts much smaller than the inverse square of the cutoff retain the whole norm. Here we resolve the bounded quadratic window. Every subsequential fixed-input norm profile in that window is the Laplace transform of a positive measure of the outgoing physical record, plus the real bulk norm. In particular strong convergence at a lossy pair requires the quadratic cutoff-shift product to diverge.

[Actual coupled generator and real weak limit](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md) · [Joint shift limits](https://github.com/the-omega-institute/trureturing-experiments/blob/1282c184d5b604f3115f5c9706b302b92b489dc8/experiments/quantum-geometry/radiation-diagonal-shift-limits/README.md) · [Physical record representation](https://github.com/the-omega-institute/trureturing-experiments/blob/90700485f6c3e661add12e1b6daa43641fbce8c0/experiments/quantum-geometry/radiation-finite-cutoff-records/README.md)

## Vertical analytic propagation

Use the actual increasing analytic drift clock on a compact interval contained in the first transition neighborhood. Write \(W=1+N_1+N_2\), \(P_M=\mathbf1_{\{N_1+N_2\le M\}}\), \(A_M(z)=P_M A(z)P_M\), with zero generator on the exterior. The fixed Hermite bandwidth and analytic coefficient bounds give
\[
 \|A_M(z)\|+\|A_M'(z)\|\le C(M+1)^2
\]
on a common complex strip, and both operator actions on each fixed finite Hermite vector have bounds independent of \(M\). Let \(U_M(t,s)\) be the identity-extended real unitary section and \(\widetilde U_{\delta,M}(t,s)\) its common lower-shift evolution, also with identity exterior. The latter is contractive because the fixed-shift drift has positive imaginary damping.

The coordinate-independent finite analytic solution on the common simply connected strip obeys exact composition along paths. Define its vertical evolution
\[
 D_{r,M}(\delta)=U_M(r-i\delta,r),\qquad
 \partial_\delta D_{r,M}=-A_M(r-i\delta)D_{r,M},\quad D_{r,M}(0)=1.
\]
In this display \(U_M\) denotes the finite analytic extension. The change of variable \(z=r-i\delta\) in the Schrödinger equation gives the displayed minus sign. Direct composition yields
\[
 \widetilde U_{\delta,M}(t,s)
   =D_{t,M}(\delta)U_M(t,s)D_{s,M}(\delta)^{-1}.       \tag{1}
\]
Both vertical maps and their inverses have norm at most \(\exp(C\delta(M+1)^2)\). For \(\lambda_M=\delta_M(M+1)^2\) bounded, \(D_{r,M}(\delta_M)\) and its inverse converge strongly to the identity on every fixed Hilbert vector, uniformly over \(r\) in the compact interval. Indeed for finite Hermite \(\phi\), variation of constants comparing the vertical solution to the constant path \(\phi\) gives
\[
 \|(D_{r,M}(\delta_M)-1)\phi\|
     \le \delta_M e^{C\lambda_M}\sup_{0\le v\le\delta_M}\|A_M(r-iv)\phi\|.
\]
The inverse estimate follows by multiplying the difference by the inverse. Extend from the finite Hermite core using uniform boundedness.

Write \(H_M(r)=A_M(r)/(M+1)^2\), a uniformly bounded self-adjoint operator. Comparing the vertical evolution with the constant vertical generator \(-A_M(r)\), Duhamel and the derivative bound give
\[
 \|D_{r,M}(\delta)-e^{-\delta A_M(r)}\|
 \le C\delta^2(M+1)^2 e^{C\delta(M+1)^2}.              \tag{2}
\]
The constant \(C\) may be enlarged throughout. Thus, in any bounded quadratic window, (2) tends to zero. Moreover \(H_M(r)\to0\) strongly by testing on finite Hermite vectors and using uniform boundedness. Every continuous function \(f\) on the common spectral interval satisfies \(f(H_M(r))\to f(0)1\) strongly, by polynomial approximation.

## The fixed-input norm profile

Fix an ordered pair \(s<t\), an input \(x\), and let \(y=V(t,s)x\) be the real weak limit. Define \(r_M=U_M(t,s)x-y\). Unitarity and weak convergence give
\[
 r_M\rightharpoonup0,\qquad
 \|r_M\|^2\longrightarrow d_x:=\|x\|^2-\|y\|^2=\|O_{t,s}x\|^2 .
\]
The physical outgoing record map \(O_{t,s}\) satisfies the last identity by the exact forward norm balance on the established interval. By (1), (2), and the fixed-input vertical convergence at the source,
\[
 \widetilde U_{\delta_M,M}(t,s)x
     = y+e^{-\lambda_M H_M(t)}r_M+o(1)
\]
in Hilbert norm, uniformly for \(\lambda_M\) in each fixed compact subset of \([0,\infty)\) when \(x,s,t\) are fixed. The cross inner product of the two displayed terms tends to zero because \(e^{-\lambda_M H_M(t)}y\to y\) strongly and \(r_M\) is weak-null. Let \(E_{H_M(t)}\) denote the spectral resolution of the terminal normalized finite Hamiltonian, and define the finite measure
\[
 \mu_{M,x}(B)=\langle r_M,E_{H_M(t)}(B)r_M\rangle .
\]
It has support in one fixed compact interval \([-C,C]\) and mass converging to \(d_x\). It follows that
\[
 \boxed{\displaystyle
 \|\widetilde U_{\delta_M,M}(t,s)x\|^2
    =\|V(t,s)x\|^2+\int e^{-2\lambda_M e}\,d\mu_{M,x}(e)+o(1).}       \tag{3}
\]
The same formula holds for zero-padded shifted sections, since their difference on the fixed input is the exterior component \((1-P_M)x\), which tends to zero.

Every subsequence of cutoff indices has a further subsequence on which \(\mu_{M,x}\) converges weakly as finite measures to a positive measure \(\mu_x\). Its mass is \(d_x\). For every fixed \(\lambda\ge0\), use the shift \(\delta_M=\lambda/(M+1)^2\) along this same subsequence. Equation (3) and contractivity imply
\[
 \int e^{-2\lambda e}\,d\mu_x(e)\le d_x .
\]
If \(\mu_x([-C,-\epsilon])>0\) for some \(\epsilon>0\), the left side would be at least \(e^{2\lambda\epsilon}\mu_x([-C,-\epsilon])\), unbounded as \(\lambda\to\infty\). Thus \(\mu_x\) is supported on \([0,C]\). This support is a consequence of the exact shift contractivity even though the actual terminal Hamiltonian itself is indefinite.

For any \(\lambda_M\to\lambda<\infty\) along this subsequence the limit profile is
\[
 n_x(\lambda)=\|V(t,s)x\|^2+
              \int_{[0,C]} e^{-2\lambda e}\,d\mu_x(e).
\]
This follows also for varying \(\lambda_M\) from uniform continuity of the integrand on the two compact parameter intervals. The extra norm above the bulk value is completely monotone, with \(n_x(0)=\|x\|^2\) and
\[
 \lim_{\lambda\to\infty}n_x(\lambda)
    =\|V(t,s)x\|^2+\mu_x(\{0\}).
\]
The last equality concerns a fixed subsequential profile. It leaves growing diagonal shifts with \(\lambda_M\to\infty\) open.

There is also a conclusion without taking subsequences. If \(\limsup_M\lambda_M\le L<\infty\), the lower bound \(e^{-2\lambda_M e}\ge e^{-2C\lambda_M}\) on the entire common spectral interval gives
\[
 \boxed{\displaystyle\liminf_M
 \|\widetilde U_{\delta_M,M}(t,s)x\|^2
 \ge\|V(t,s)x\|^2+e^{-2CL}\|O_{t,s}x\|^2 .}          \tag{4}
\]
For every lossy input the bound strictly exceeds the bulk norm squared. Along any bounded quadratic subsequence, strong convergence to the real contraction is therefore impossible. In particular at a pair with nonzero actual outgoing norm on some input, a vanishing-shift schedule giving strong operator convergence to \(V(t,s)\) must satisfy \(\delta_M(M+1)^2\to\infty\). The earlier sufficient condition \(\delta_M(M+1)\to\infty\) remains valid. These conditions leave a specific intermediate window.

## A common spectral measure on the physical record space

On a compact strictly postcritical interval \([a,b]\) in the first drift neighborhood, use the established outgoing physical record representation \(J_M=J_M^o:\mathcal R_o(a,b)\to H\). It is a contraction, \(\|J_M z\|\to\|z\|\) for every \(z\), and
\[
 \|J_M O_{b,s}x-[U_M(b,s)x-V(b,s)x]\|\longrightarrow0
 \qquad(a\le s\le b).
\]
The homogeneous records \(O_{b,s}x\) span a dense subspace by the forced outgoing reachability construction. Their chronological difference also gives every shorter interval record \(O_{t,s}x=O_{b,s}x-O_{b,t}V(t,s)x\) as an element of that span.

At the common terminal time \(b\), consider the positive operator maps
\[
 \Phi_M(f)=J_M^* f(H_M(b))J_M,\qquad f\in C([-C,C]).
\]
Their operator norm is at most \(\|f\|_\infty\). Choose a countable norm-dense set of functions and a countable dense set of record test vectors. The bounded scalar matrix entries admit a common diagonal subsequence on which all these entries converge. Uniform bounds extend convergence to all continuous \(f\) and all test vectors, defining a bounded positive linear map \(\Phi\). Since \(J_M^*J_M\to1\) in the weak operator topology, \(\Phi(1)=1\). Positivity holds because the corresponding finite maps are positive.

For each homogeneous record \(z=O_{b,s}x\), the scalar functional \(f\mapsto\langle z,\Phi(f)z\rangle\) is exactly integration against a subsequential limit of the scalar residual measures in (3), by the norm reconstruction of the residual and uniform boundedness of \(f(H_M(b))\). Its support is nonnegative. For every nonnegative continuous \(f\) vanishing on \([0,C]\), this says \(\langle z,\Phi(f)z\rangle=0\) for all these records. The positive operator \(\Phi(f)\) must kill each such record and hence their dense span. Thus \(\Phi(f)=0\). Taking positive and negative parts of real functions and complex linear combinations shows that \(\Phi\) factors through \(C([0,C])\). The scalar Riesz representation theorem applied to all vector matrix entries, with polarization, defines a normalized positive operator-valued measure on \([0,C]\). Denote it by \(\mathsf P_b\). Its weakly countably additive matrix entries are the corresponding finite scalar measures.

Along the chosen common subsequence, all fixed homogeneous input profiles for terminal \(b\) therefore satisfy
\[
 \boxed{\displaystyle
 n_{s,x}(\lambda)=\|V(b,s)x\|^2+
      \left\langle O_{b,s}x,
       \left(\int_{[0,C]} e^{-2\lambda e}\,d\mathsf P_b(e)\right)
        O_{b,s}x\right\rangle .}                       \tag{5}
\]
The operator-valued measure does not depend on the particular admissible representation \(J_M\) along any subsequence on which its matrix limits exist. Indeed two such representations agree asymptotically in norm on every homogeneous record by approximation of the same real residual, and hence on the full record space by density and contractivity. Thus their compressed continuous spectral functions differ weakly by a vanishing amount. Whether the normalized terminal spectral measure has a unique full-sequence limit, and whether its mass at zero vanishes, remain open. The construction is on the actual coherent outgoing Hilbert space rather than a separate norm parameter for each bulk state.

## Replay

The companion script checks the finite analytic vertical factorization for a genuinely time-dependent noncommuting Hermitian banded matrix and its positive drift. It compares its vertical segments with the corresponding normalized terminal spectral exponential at bounded quadratic shift. A finite model with moving orthogonal record subspaces then checks (3)–(5) exactly up to floating-point errors, including a nontrivial common record spectral measure with a zero-energy component. The infinite-dimensional support and norm statements follow from the argument above and the actual pinned radiation results.
