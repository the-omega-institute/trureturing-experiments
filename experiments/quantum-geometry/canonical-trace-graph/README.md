# Abelian canonical constraints from the classical trace graph

In the regular material spatial gauge, the small classical solution for the metric trace momentum gives a local canonical system of strongly Poisson-commuting constraints. The new row is affine in the original trace momentum and uses the exact log-volume coordinate. A damped transport inverse relates its fixed smearings to the original reduced lapse smearings on the constraint surface. [Research issue #2132](https://github.com/the-omega-institute/trureturing-experiments/issues/2132) · [Local trace-momentum graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131)

## Exact trace coordinates

Use the aligned expanding marked reference and the complete fixed-profile scalar row in the regular material spatial chart. Write \(V_\gamma=\sqrt{\det\gamma}\), \(Q=(2/3)\log(V_\gamma/V_{\gamma,0})\), and \(\gamma=e^Q\bar\gamma\) with fixed determinant for \(\bar\gamma\). If \(T=\gamma_{ij}\pi^{ij}\) and \(\pi_{\rm tf}^{ij}=\pi^{ij}-T\gamma^{ij}/3\), the metric canonical one-form is
\[
 \int\pi^{ij}\delta\gamma_{ij}
   =\int T\delta Q+\int (e^Q\pi_{\rm tf}^{ij})\delta\bar\gamma_{ij}.
\]
The trace part of the second term vanishes because the determinant is fixed. Thus \(Q,T\) form an exact canonical pair. Denote the other canonical coordinates and momenta by \(z\), including local coordinates for \(\bar\gamma\) and their conjugate momenta. The spatial reduction removed the label one-form. Its remaining Poisson bracket uses this canonical split. [Material gauge and reduced shift](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

Write \(y=(Q,z)\). Fix a sufficiently small neighborhood of the free data \(y\) and denote the unique small trace solution by \(T=\Psi(y)\). The reduced density is a smooth local expression \(\mathscr H(y,T,\partial T)\), with up to two spatial derivatives of the free data and at most one of \(T\). At a graph point its differential is
\[
 \delta\mathscr H=L_y\,\delta T+K_y\,\delta y,\qquad
 L_y=a_y+b_y\cdot\partial,
\]
where \(K_y\) is the differential in the other fields with \(T\) fixed. The positive coefficient \(a_y\) lies near \(2h\) and \(b_y\) lies near zero. The latter fact follows from the vanishing spatial momentum of the reference. The coefficient of \(\partial T\) enters through the squared pressure momentum. [Regular Legendre density](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Positive scalar root](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## Differentiating the graph

Work at a fixed finite order \(m\ge4\) and shrink the \(C^{m+3}\) neighborhood of the free data as needed. The initial graph theorem gives a uniformly small solution in \(C^{m+1}\). For a general coefficient pair \(a,b\) in the corresponding local ranges, solve \(L u=g\) on the torus with \(L=a+b\cdot\partial\). If \(\phi_t\) is the flow of \(b\), the inverse is
\[
 (L^{-1}g)(x)=
 \int_0^\infty
   \exp\!\left(-\int_0^t a(\phi_{-s}(x))\,ds\right)
   g(\phi_{-t}(x))\,dt .
\]
Differentiating along the characteristic gives \(Lu=g\). Homogeneous solutions vanish by the positive damping along backward characteristics. For any fixed derivative order \(j\le m\), the flow derivatives through order \(j\) have at most exponential growth whose rate can be made smaller than the damping. In fact the first derivative is controlled by \(\|Db\|_\infty\); differentiating the flow equation repeatedly gives at order \(i\) a bound \(C_i e^{i\delta t}\) for any \(\delta>\|Db\|_\infty\), with uniform \(C_i\) on a small coefficient neighborhood. Differentiating the damping factor adds bounded coefficient derivatives and polynomial time factors. A strict margin \(m\delta<\inf a\) makes the integral bounded on each such \(C^j\) space. This inverse controls a fixed number of derivatives and requires no estimate gaining a derivative.

The same argument solves \(L_y^*N=f\). With coordinate volume pairings its adjoint is \(a_y-\operatorname{div}b_y-b_y\cdot\partial\). The integral uses the forward \(b_y\)-flow, and \(a_y-\operatorname{div}b_y\) remains positive in the small neighborhood. Coefficients \(a_y,b_y\) on the graph are \(C^m\), so the adjoint inverse can be used at least on \(C^{m-1}\).

For clarity, the dependence of \(\Psi\) on \(y\) follows without an implicit function theorem that gains derivatives. Subtract the rows at \(y+\Delta y,\Psi(y+\Delta y)\) and \(y,\Psi(y)\) by averaging their differentials along the joint segment. The averaged \(L\) stays in the same positive coefficient neighborhood. Its \(C^m\) inverse gives
\[
 \|\Psi(y+\Delta y)-\Psi(y)\|_{C^m}
       \le C\|\Delta y\|_{C^{m+3}} .
\]
For the linearized formula, subtract \(L_y\,\Delta T+K_y\,\Delta y\) from the exact row difference with \(\Delta T=\Psi(y+\Delta y)-\Psi(y)\). Coefficients differ by \(O(\|\Delta y\|_{C^{m+3}})\) in \(C^{m-1}\), and the derivative of \(\Delta T\) lies in \(C^{m-1}\) with the same smallness. The remainder is quadratic in the free-data difference in this weaker norm. The inverse therefore gives a Fréchet derivative into \(C^{m-1}\),
\[
 D\Psi_y[\delta y]=-L_y^{-1}K_y[\delta y].
\]
The derivative varies continuously in the same norms by the inverse comparison on the linearized equations, using the \(C^m\) bound on solutions and then comparing in \(C^{m-1}\).

## Strong canonical closure

For a fixed real smooth test \(f\), set
\[
               G[f]=\int f\bigl(T-\Psi(Q,z)\bigr).
\]
At a point on the graph choose \(N_f\) such that \(L_y^*N_f=f\) and hold that lapse fixed when varying phase data. The derivative formula and integration by parts yield
\[
 \mathrm dG[f]
  =\int f\,\delta T+\int N_f K_y[\delta y]
  =\mathrm dH^{D_0}[N_f] .
\]
This also expresses the canonical variational derivatives of \(G[f]\) in terms of local jets and the \(C^{m-1}\) lapse. Since \(m-1\ge3\), the variational derivatives used for the canonical bracket are continuous. To apply the reduced scalar bracket identity with finite-regularity graph data and these smears, approximate the data and smears smoothly inside the regular chart. Both sides depend continuously on the finitely many spatial derivatives of the data and on the two derivatives of the lapse required by the local variation. The identity therefore passes to the graph, where the original density is zero. The equality of differentials then gives \(\{G[f],G[g]\}=0\) on \(T=\Psi(y)\).

The bracket is independent of \(T\): the derivative in that variable is the prescribed \(f\) or \(g\), and all other derivatives come from \(\Psi(Q,z)\). Its zero value at the graph point with the same \(y\) therefore implies
\[
                 \{G[f],G[g]\}=0
\]
throughout a nearby product neighborhood. The conjugate coordinate has the exact bracket \(\{Q(x),G[f]\}=f(x)\). The graph constraints and the full fixed-profile scalar row have the same local zero set. The new scalar row is nonlocal through the solution graph, and the result establishes its classical Poisson relations with fixed smooth tests. A common quantum representation of this nonlinear graph still requires a construction. [Classical first-class scalar bracket](https://github.com/the-omega-institute/trureturing-experiments/pull/2003) · [Parent hypersurface-deformation algebra](https://github.com/the-omega-institute/trureturing-experiments/pull/2030)

## Replay

    python3 -B ch39-canonical-trace-graph.py

The replay reconstructs both a damped transport solution and its adjoint for a nonconstant periodic drift. It verifies the adjoint pairing and characteristic convergence, then checks the Fourier inverse for a constant drift exactly.
