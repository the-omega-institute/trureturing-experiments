# Signed normalized energy spectra of the strict physical history

The quadratic cutoff-shift profile assigns a positive spectrum to outgoing physical records at a strict terminal time. The reversed construction assigns a negative spectrum to incoming records at a strict source time, when both are measured by the same forward Hamiltonian. We identify these spectra in one fixed physical history Hilbert space. At each intermediate time the spectrum has a canonical zero-energy bulk block, nonnegative outgoing past block and nonpositive incoming future block. The first moment is a Lipschitz monotone family, with a positive weak derivative acting only on records.

[Actual strict bidirectional physical scattering](https://github.com/the-omega-institute/trureturing-experiments/blob/754546441569f08469a7bac75fff01ad9ffc24a7/experiments/quantum-geometry/radiation-coupled-physical-records/README.md) · [Real finite-cutoff record reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/90700485f6c3e661add12e1b6daa43641fbce8c0/experiments/quantum-geometry/radiation-finite-cutoff-records/README.md) · [Quadratic-window spectrum](https://github.com/the-omega-institute/trureturing-experiments/blob/db3a05c74a31bbe8ff3b50544ce4ab05907964e2/experiments/quantum-geometry/radiation-cutoff-shift-profile/README.md) · [Time-dependent first moment bounds](https://github.com/the-omega-institute/trureturing-experiments/blob/37eb5e4e9fecaa642f00876b6167f584e05da6b4/experiments/quantum-geometry/radiation-cutoff-profile-time-bound/README.md)

## The fixed history space and its three physical subspaces

Fix a compact strictly postcritical interval \([a,b]\) inside the established first transition neighborhood. Let \(\mathcal G=H\oplus\mathcal R_o(a,b)\) be the terminal bulk and outgoing physical record Hilbert space. At each \(t\in[a,b]\), the strict physical scattering unitary on \([t,b]\), with the past outgoing record carried through unchanged, gives a unitary identification
\[
 \mathcal G \cong \mathcal R_o(a,t)\oplus H\oplus\mathcal R_i(t,b).
 \tag{1}
\]
The middle summand consists of the isometric history vectors
\[
 W(t)x=(V(b,t)x,O_{b,t}x)\in\mathcal G.
\]
The past outgoing summand is simply the earlier interval's records extended by zero in the terminal outgoing space. The future incoming summand is the image of prescribed incoming records supported on \((t,b)\) under the physical driven evolution, with zero bulk at \(t\) and zero earlier outgoing record. These three mutually orthogonal closed subspaces exhaust \(\mathcal G\), by the strict scattering unitarity. For \(t_1<t_2\) the past record subspace at \(t_1\) is contained in that at \(t_2\). The future incoming subspace at \(t_2\) is contained in that at \(t_1\) by exact chronological composition, because an incoming record supported after \(t_2\) with zero intermediate earlier data produces the same terminal history when started from either time.

Let \(J_M^o\) be the full terminal high-occupation representation of outgoing records in the real finite sections and put \(K_M(x,z)=x+J_M^o z\). These maps have uniformly bounded norm at most \(\sqrt2\) and are asymptotically isometric on each fixed vector of \(\mathcal G\). In particular \(K_M^*K_M\to1\) weakly. By the history reconstruction,
\[
 \|K_M W(t)x-U_M(b,t)x\|\to0
\]
for every fixed \(t,x\).

For each fixed \(t\), choose the corresponding outgoing reconstruction \(J_M^{o,t}\) on \((a,t)\) and incoming reconstruction \(J_M^{i,t}\) on \((t,b)\), the latter at its source \(t\). The real finite sections transport each earlier residual to the same residual at \(b\). Consequently for the past outgoing subspace the corresponding vector \(z\in\mathcal G\) satisfies
\[
 \|U_M(t,b)K_M z-J_M^{o,t}z\|\longrightarrow0 .
 \tag{2}
\]
Here and below record vectors can be identified through their physical summand by (1). The equality first holds for every earlier homogeneous interval record by the exact residual transport, then by density and boundedness. On the future incoming summand (2) holds with \(J_M^{i,t}\) in place of \(J_M^{o,t}\), by the strict finite-cutoff scattering intertwining for \([t,b]\). For that statement the outgoing reconstruction on \((t,b)\) agrees asymptotically on each record with the restriction of the full terminal \(J_M^o\): both reconstruct the same finite interval residuals, and those records span densely. Thus both identifications refer to the same terminal history embeddings \(K_M\).

## A common normalized spectrum at all countably chosen times

Write \(N=M+1\), \(H_M(t)=P_M A(t)P_M/N^2\), and use the identity-extended real finite sections. The conjugated normalized energy on their terminal Hilbert space is
\[
 T_M(t)=U_M(b,t)H_M(t)U_M(t,b).
\]
It is self-adjoint, has uniformly bounded norm at most \(C_0\), and differentiating the source and target factors gives
\[
 T'_M(t)=U_M(b,t)H'_M(t)U_M(t,b),\qquad
 0\le T'_M(t)\le C_1\,1 .                             \tag{3}
\]
In fact the derivative terms from the two real propagators cancel since \(A_M(t)=N^2 H_M(t)\) commutes with \(H_M(t)\).

For any countable dense set of times, including the endpoints, extract a common subsequence on which all matrix entries of
\[
 \Phi_{M,t}(f)=K_M^* f(T_M(t))K_M,\qquad
 f\in C([-C_0,C_0])
\]
converge on countable dense sets of functions and vectors. Uniform boundedness extends to all functions and vector matrix entries. Positivity and asymptotic isometry make each limit map positive and unital. Equation (3) gives a uniform operator-norm Lipschitz bound for \(T_M(t)\). For any polynomial function \(f\) this gives a uniform norm continuity modulus for \(\Phi_{M,t}(f)\), independent of \(M\), by telescoping the powers of \(T_M\). Uniform polynomial approximation to a continuous \(f\) on the common spectral interval extends a uniform modulus to all continuous \(f\). Consequently the same subsequence converges weakly on every time, and the positive unital maps \(\Phi_t(f)\) have continuous matrix entries in \(t\). Scalar Riesz representation and polarization give normalized positive operator-valued measures \(\mathsf P_t\) for these maps on the common compact spectral interval.

For every \(x\), the fixed-time strong-zero action \(H_M(t)x\to0\) and bounded spectral calculus imply \(f(H_M(t))x\to f(0)x\) in norm. The identity for history vectors and the asymptotic isometry of \(K_M\) therefore give
\[
 \Phi_t(f)W(t)x=f(0)W(t)x .                            \tag{4}
\]
Equation (2) identifies the compressed past outgoing spectrum with the earlier positive outgoing record spectrum at \(t\), constructed along the same subsequence. It is supported on \([0,C_0]\). The future incoming spectrum is measured by \(H_M(t)\) at the original source, whereas reversal of the analytic clock uses the reversed generator \(-A\). The actual reverse drift remains positive. The same bounded quadratic spectral proof applied on the reversed strict interval therefore shows that the negative of its physical source spectrum is supported on \([0,C_0]\). Equivalently, the compressed forward spectrum on the future incoming summand is supported on \([-C_0,0]\).

For any positive operator-valued measure, a spectral event whose scalar quadratic form vanishes on a subspace annihilates that subspace, by its positive square root. Thus positive-energy events annihilate both the future incoming summand and the bulk, while negative-energy events annihilate both the past outgoing summand and the bulk. Each such event has all its range in its respective record summand. The zero-energy event is the identity minus the positive and negative spectral events (weak countable additivity), so it is block diagonal as well. This proves the entire spectrum is block diagonal with respect to (1):
\[
 \boxed{\displaystyle
 \mathsf P_t=\mathsf P_t^o\oplus(\delta_0\,1_H)
                         \oplus\mathsf P_t^i,}
 \tag{5}
\]
where \(\mathsf P_t^o\) is nonnegative in spectral support and \(\mathsf P_t^i\) is nonpositive in spectral support. The two record spectra may each have their own zero atom. The bulk block is exactly the point mass at zero on the entire current bulk subspace.

This construction uses the actual strict physical scattering and both directional norm balances. Its limits along a given common subsequence are independent of the choice of terminal record embeddings, since any two admissible reconstructions agree asymptotically on the dense span of homogeneous records and hence on all fixed records. Full-sequence uniqueness is open.

## Monotone chronological energy and its derivative

Let \(T(t)=\Phi_t(e\mapsto e)\). It is a self-adjoint bounded operator on \(\mathcal G\). Taking weak limits in (3) gives
\[
 0\le T(t_2)-T(t_1)\le C_1(t_2-t_1)1
                     \quad(t_1\le t_2).                 \tag{6}
\]
Thus it is a norm-Lipschitz monotone family. In its time-dependent physical summands it has the signed form
\[
 T(t)=B_o(t)\oplus0\oplus[-B_i(t)],
 \quad 0\le B_o(t)\le C_1\mathcal M_{t-r},
 \quad 0\le B_i(t)\le C_1\mathcal M_{r-t}.
 \tag{7}
\]
The first outgoing age bound is the positive-drift source-jump estimate on the earlier interval. The second is the same argument in reverse time, where the forward derivative of the reversed generator is again the positive original derivative. Its record age measured from the reversed terminal is \(r-t\). All inequalities hold as forms on their stated record spaces.

For clarity, \(T(t)\) has a weak operator derivative \(D(t)\) for almost every \(t\), with \(0\le D(t)\le C_1\,1\). Indeed scalar matrix entries are Lipschitz, and one can take a countable rational complex dense vector subspace to choose a common full-measure set where the derivatives of all its pairings exist. Inequality (6) extends the derivative forms by boundedness and positivity to the Hilbert space and identifies the limits of all difference quotient pairings by density. Every scalar pairing is absolutely continuous, and hence
\[
 T(t_2)-T(t_1)=\int_{t_1}^{t_2}D(t)\,dt
\]
in the weak sense. Extend \(D\) by zero on the exceptional null set to obtain weak measurability. No norm differentiability is assumed.

For a fixed finite Hermite vector \(x\), the history \(W(t)x\) is Lipschitz in \(t\). The finite source derivative satisfies \(\|\partial_t[U_M(b,t)x]\|\le C_x\) uniformly over the real compact interval, since it is the unitary applied to \(iA_M(t)x\). From the norm and Gram convergence of two histories, the bound passes to the norm difference \(\|W(t+u)x-W(t)x\|\le C_x|u|\). Since \(T(t)W(t)x=0\) by (4), and \(T(t+u)\) kills \(W(t+u)x\), it follows that
\[
 |\langle W(t)x,[T(t+u)-T(t)]W(t)x\rangle|
 \le C_0\,\|W(t)x-W(t+u)x\|^2\le C_0C_x^2 u^2 .
\]
At each time of weak differentiability this gives zero expectation of \(D(t)\) on every finite Hermite history, and positivity and density make \(D(t)\) annihilate the entire current bulk subspace.

The remaining past/future cross term vanishes as well. Take two fixed record vectors with past outgoing support bounded strictly before \(t\) and future incoming support bounded strictly after \(t\). These vectors belong to the same two orthogonal physical record summands for all times in a neighborhood of \(t\), by the nesting consequence of (1). Thus the exact off-block first-moment matrix element is identically zero there by (5), and its derivative pairing is zero. For any given \(t\) of weak differentiability, extending approximations in those separated supports to all past and future records proves the assertion. Therefore the weak derivative is positive and block diagonal on the two record subspaces at almost every time, with zero current bulk block.

Equations (5)–(7) connect the chronological physical scattering with the finite real Hamiltonian's normalized high-occupation spectrum. They do not determine the two record zero-energy atoms.

## Replay

The finite fixture uses an exactly reversible discrete chronological scattering and a time-dependent signed spectrum with nonnegative past record ages, zero bulk and nonpositive future record ages. It verifies block support, positive spectral-event cross terms and zero-atom normalization, monotone chronological first moments, and the age bounds. These fixtures check the algebraic consequences separately from the actual infinite-dimensional reconstruction and energy proof above.
