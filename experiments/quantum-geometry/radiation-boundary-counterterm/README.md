# Terminal occupation corrections for a prescribed radiation domain

Consider the autonomous one-standing-mode radiation quartic with positive free oscillator, real nonzero coupling, and pure degree-four Wick ordering. In the non-essentially-self-adjoint regimes, fix any parity-preserving self-adjoint extension \(H_{\mathcal L}\) of the minimal operator. There is a sequence of finite occupation matrices, obtained by adding a Hermitian correction supported on the last one or two indices of each parity block, whose zero-padded operators converge strongly in resolvent to \(H_{\mathcal L}\) along the full cutoff sequence. This includes singular projections of the chosen boundary plane onto some terminal occupation blocks. [Occupation-cutoff results](https://github.com/the-omega-institute/trureturing-experiments/pull/2390) · [Boundary-correction question](https://github.com/the-omega-institute/trureturing-experiments/issues/2395)

## The missing action at a terminal block

Work on a single parity block and let \(J\) be the infinite width-\(m\) expression with \(m=1\) or \(2\). Above a fixed initial index the outer coefficient is nonzero. All \(2m\) entries of regular recurrence initial data give a unique tail solution at spectral parameter zero. Denote their finite-dimensional complex vector space by \(V\). We identify \(V\) with any fixed initial block above the first irregular rows.

With upper retained parity index \(K\), write \(P_K\) for the orthogonal occupation projection. The final \(m\) retained values of a tail \(v\in V\) form a column
\[
                           X_K(v)=(v_{K-m+1},\ldots,v_K).
\]
The omitted action on these same indices in \(P_K Jv-P_K J P_Kv\) is a column \(Y_K(v)\). It is an invertible triangular linear map of the next \(m\) exterior values, since each outer band coefficient is nonzero. Hence the map \(v\mapsto(X_K(v),Y_K(v))\) is an isomorphism from \(V\) to \(\mathbb C^m\oplus\mathbb C^m\). The boundary form of the exact recurrence at \(K\) is
\[
    W_K(v,w)=X_K(v)^*Y_K(w)-Y_K(v)^*X_K(w).
\]
For real-energy homogeneous tails the Green identity makes this pairing independent of \(K\) above the initial block. Its multiplication by \(i\) gives a Hermitian form of signature \((m,m)\).

## The desired plane and nonsingular approximants

The square-summable zero-energy tails supply the boundary trace coordinates for the minimal/maximal quotient. With two square-summable oscillatory branches the trace form has signature \((1,1)\). In width two an additional exponentially decaying branch is square summable and has zero flux against all square-summable tails. With four square-summable oscillatory branches the trace form has signature \((2,2)\). The first-critical double roots have the same branch count and signatures as their respective two- and four-branch cases. These statements follow from the radiation occupation asymptotics and the zero-energy trace reference constructions.

Take the preimage in the square-summable tail space of the isotropic boundary plane for the chosen extension. This subspace \(L\subset V\) has dimension \(m\). In the width-two case with deficiency one its dimension includes the decaying radical. Every two vectors of \(L\) have zero Green pairing. Since \(V\) has dimension \(2m\) and the form has signature \((m,m)\), \(L\) is a maximal isotropic subspace of the full tail space.

If the \(X_K\) projection of this plane is invertible, its image has graph form
\[
                         Y_K=B_K X_K
\]
for a Hermitian \(m\times m\) matrix \(B_K\). Indeed \(W_K=0\) on the graph makes \(B_K=B_K^*\). When \(X_K\) is singular on \(L\), approximate \(L\) arbitrarily closely by a maximal isotropic plane with invertible \(X_K\) projection. To see that such planes are dense, in the \((X,Y)\) coordinates use the variables \(U=X+iY,\ V_0=X-iY\). Isotropy gives \(\|U\|=\|V_0\|\) throughout the plane. Both coordinate projections are injective, hence bijective onto \(\mathbb C^m\). The plane is \(V_0=T U\) with \(T\) unitary. Its \(X\) projection is invertible exactly when \(I+T\) is invertible. Multiplying \(T\) by a unit-modulus scalar arbitrarily close to one avoids the finitely many forbidden values. Pulling these approximations back by the finite-edge isomorphism proves density for each fixed \(K\), without a condition on its inverse norm as \(K\) grows.

There is a basis of \(L\) that starts with reference tails \(v_1,\ldots,v_d\) spanning the selected boundary coordinates, where \(d\) is the positive deficiency index of this parity. If \(L\) also contains a decaying radical, complete the basis by this branch. Extend each tail by the same fixed cutoff near the initial occupation to an infinite sequence \(\phi_j\). It is square summable, and \(J^*\phi_j\) has finite support.

For each \(K\), choose a transverse maximal isotropic plane \(L_K\) and basis \(v_{j,K}\) sufficiently close to the corresponding basis of \(L\) that their cutoff extensions \(\phi_{j,K}\) satisfy
\[
 \|P_K(\phi_{j,K}-\phi_j)\|
   +\|P_K J(\phi_{j,K}-\phi_j)\|\le 1/K .
\]
Such closeness is always possible. At a fixed \(K\) both quantities depend on finitely many evaluations of elements of \(V\), so they are continuous in the fixed initial data coordinates. Perturbation tolerances can therefore depend on \(K\), even when a small component of a growing solution has large values at the wall. Only finite sections of the approximating tails are used.

Let \(B_K\) be the Hermitian graph matrix for \(L_K\) and \(E_K:\mathbb C^m\to P_K\ell^2\) the embedding onto the last \(m\) indices. Define the finite matrix
\[
           J_K^{\rm corr}=P_KJP_K+E_K B_K E_K^* .
\]
Its zero extension to the exterior is self-adjoint for every \(K\). For a basis tail from \(L_K\), the correction exactly supplies the missing action, so
\[
           J_K^{\rm corr}P_K\phi_{j,K}=P_K J\phi_{j,K}
\]
for \(K\) above the cutoff used to create the reference functions.

## Strong resolvent convergence

The domain of the chosen self-adjoint extension is the minimal closed domain plus the span of the \(d\) selected reference functions, since their traces form a basis of its boundary plane. The span of all finite occupation sequences and those references is thus a graph core for the extension.

For every fixed finite sequence \(f\), both \(f\) and its finite-band image eventually lie well before the wall, giving \(J_K^{\rm corr}f=Jf\). Each reference has approximating finite vector \(P_K\phi_{j,K}\). The bound above and the exact missing-action identity show
\[
      P_K\phi_{j,K}\longrightarrow\phi_j,\qquad
      J_K^{\rm corr}P_K\phi_{j,K}\longrightarrow J^*\phi_j .
\]
Thus every vector \(\psi\) in the extension's graph core has finite approximants \(\psi_K\to\psi\) with \(J_K^{\rm corr}\psi_K\to H_{\mathcal L}\psi\).

For any nonreal \(z\), the self-adjoint resolvents of the corrected matrices have norm at most \(1/|\operatorname{Im}z|\). On the dense set of vectors \(g=(H_{\mathcal L}-z)\psi\) for core vectors \(\psi\), let \(g_K=(J_K^{\rm corr}-z)\psi_K\). Then \(g_K\to g\), and
\[
    \|(J_K^{\rm corr}-z)^{-1}g-\psi\|
        \le \|g-g_K\|/|\operatorname{Im}z|+\|\psi_K-\psi\|
        \longrightarrow 0.
\]
Uniform bounds extend convergence to the whole Hilbert space. Applying the construction independently to each of the two parity blocks gives full strong resolvent convergence of the corrected oscillator sections to any specified parity-preserving extension.

The boundary correction acts only on the final \(m\) coordinates of each parity block, with rank at most \(m\). Its size may grow, as required near singular projections. The construction demonstrates how a chosen domain can be realized using finite matrices. The physical rule selecting the domain is still open.

## Replay

    python3 -B ch39-radiation-boundary-counterterm.py

Use NumPy and SciPy. The representative symbol has quantum Hamiltonian
\[
                    (a^\dagger)^3a+a^\dagger a^3+a^\dagger a .
\]
On odd parity its Jacobi row has diagonal \(n\) and upper entry \(n\sqrt{(n+1)(n+2)}\), \(n=2k+1\). The leading characteristic equation has two simple unit roots. Two independent real-energy reference sequences start from initial data \((1,0)\) and \((0,1)\) at \(k=0,1\), and solve the zero-energy recurrence from \(k=1\) onward. Each real reference line is isotropic and selects a different self-adjoint domain.

The corrected final diagonal at \(K\) is obtained with \(B_K=A_1(K)\phi_{K+1}/\phi_K\). If the reference value at \(K\) vanishes or becomes numerically too small, use a nearby real line given by adding \(10^{-9}\) times the other reference, as in the graph perturbation construction. The first reference has an exact zero at \(K=1\), so the replay includes a singular wall projection. The script evaluates the resolvent of the initial odd state at \(z=i\). The two choices on adjacent large cutoffs \(4000,4001\) each change by at most \(5.3\times10^{-9}\), and their limiting values remain separated by about \(0.53635\). The unmodified matrices continue to vary with the wall.
