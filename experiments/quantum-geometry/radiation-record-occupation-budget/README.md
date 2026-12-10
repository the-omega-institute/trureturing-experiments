# An occupation lower bound for real finite-section records

Every nonzero outgoing physical record of the strict two-standing radiation evolution requires at least a linear occupation budget in its real finite-section representation. More precisely, the time integral of the squared occupation weight along its backward real finite evolution is bounded below by a positive multiple of the cutoff. The estimate holds even if the record has zero first moment in the normalized terminal energy spectrum.

## A finite Duhamel estimate

Fix a compact strictly postcritical interval \([a,b]\) in the analytic drift clock. Let \(W=1+N_1+N_2\), \(P_M=\mathbf1_{\{N_1+N_2\le M\}}\), and \(N=M+1\). The finite real unitary \(U_M(t,s)\) acts by identity outside \(P_M\). Write \(U_{\delta,M}(t,s)\) for the zero-padded lower-shift contraction. In the retained space its generator is \(A_{\delta,M}=P_M A(t-i\delta)P_M\). On this clock the normalized analytic form estimates give constants \(C_A,c>0\), uniform on the interval, with
\[
 \|W^{-1}(A_{\delta,M}-A_{0,M})W^{-1}\|\le C_A\delta,\qquad
 -\operatorname{Im} A_{\delta,M}\ge c\delta W^2\quad\text{on }P_MH .
\]
Indeed the actual Hermite bandwidth and analytic polynomial coefficient bounds control the normalized form Taylor expansion. The positive drift, including its scalar addition, gives the second bound. [Actual coupled drift and common lower shift](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md)

For \(a\le s<b\), fixed \(x\in H\), and any \(y_M\in P_MH\), put
\[
 \mathcal B_M(s;y_M)=\int_s^b\|WU_M(r,b)y_M\|^2\,dr.
\]
Differentiate \(U_M(b,r)U_{\delta,M}(r,s)x\) on the retained space. The corresponding form bound under the pairing with \(y_M\) is
\[
 \left|\langle y_M,(U_M(b,s)-U_{\delta,M}(b,s))x\rangle\right|
 \le C_A\delta \int_s^b \|WU_M(r,b)y_M\|\,\|WU_{\delta,M}(r,s)x\|\,dr .
\]
The identity extension makes no contribution to this pairing. The shifted energy identity gives \(2c\delta\int_s^b\|WU_{\delta,M}(r,s)x\|^2dr\le\|P_Mx\|^2\). Cauchy–Schwarz therefore proves the finite estimate
\[
 \boxed{\left|\langle y_M,(U_M(b,s)-U_{\delta,M}(b,s))x\rangle\right|^2
 \le \frac{C_A^2}{2c}\,\delta\,\|P_Mx\|^2\,\mathcal B_M(s;y_M).} \tag{1}
\]
Only the shifted trajectory is used in the damping integral. The budget belongs to the unshifted trajectory.

## A lower bound on every outgoing record

Let \(\mathcal R_o(a,b)\) be the physical outgoing time-resolved record space. Write \(O_{b,s}x\) for the homogeneous record extended by zero to that space. The closed span of the fixed-terminal records \(O_{b,s}x\) equals \(\mathcal R_o(a,b)\). In fact a smooth compact-time record with finitely many channel components is the outgoing trace of a distributed forced path, with zero initial and incoming data. Its corrected trace is a Bochner integral of \(O_{b,s}x(s)\), and these smooth records are dense. [Physical record reachability](https://github.com/the-omega-institute/trureturing-experiments/blob/754546441569f08469a7bac75fff01ad9ffc24a7/experiments/quantum-geometry/radiation-coupled-physical-records/README.md)

Use the physical reconstruction contractions \(J_M^o:\mathcal R_o(a,b)\to P_M H\). They converge weakly to zero on each fixed record, become isometric on fixed vectors in the limit, and satisfy
\[
 \|J_M^oO_{b,s}x-(U_M(b,s)-V(b,s))x\|\longrightarrow0 .
\]
In particular, for \(y_M=J_M^o z\) with a fixed \(z\in\mathcal R_o(a,b)\),
\[
 \langle y_M,U_M(b,s)x\rangle\longrightarrow\langle z,O_{b,s}x\rangle . \tag{2}
\]
The term involving the fixed bulk limit \(V(b,s)x\) tends to zero weakly. The record term follows from norm convergence on fixed vectors and polarization of the reconstruction Gram form. [Real finite-cutoff record reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/90700485f6c3e661add12e1b6daa43641fbce8c0/experiments/quantum-geometry/radiation-finite-cutoff-records/README.md)

Fix any \(s<b\) such that \(m_s=\|O_{b,s}^* z\|>0\), and use a unit vector \(x=O_{b,s}^*z/m_s\) in (1). Let \(C_2,c_2>0\) be the constants in the established bound \(\|U_{\delta,M}(b,s)-U_\delta(b,s)\|\le C_2e^{-c_2\delta N}\) for \(b-s\ge\delta\), where \(U_\delta\) is the infinite shifted evolution. Choose any fixed \(K\ge1\) with \(C_2\|z\|e^{-c_2 K}\le m_s/2\) and put \(\delta=K/N\). The finite error contributes at most \(m_s/2\) to the limsup of the pairing with \(y_M\). The infinite shifted map converges strongly on this fixed \(x\) to \(V(b,s)x\), so its pairing with the bounded weak-null \(y_M\) tends to zero. Since the real pairing converges to \(m_s\) by (2), the modulus on the left of (1) has liminf at least \(m_s/2\). Thus
\[
 \boxed{\liminf_{M\to\infty}\frac{1}{M+1}
     \int_s^b\|WU_M(r,b)J_M^o z\|^2\,dr
     \ \ge\ \frac{c\,m_s^2}{2C_A^2 K}>0 .} \tag{3}
\]
For each nonzero \(z\), at least one such \(s\) exists by fixed-terminal span density, so (3) also gives a positive lower bound over \([a,b]\). The same argument with reversed time, the adjoint shifted maps, and the incoming reconstruction gives the incoming analogue on some interval \([a,t]\). In that direction the real history goes forward from the reconstructed vector at \(a\), and fixed terminal bulk vectors supply the tests. [Exponential cutoff approximation](https://github.com/the-omega-institute/trureturing-experiments/blob/40eb3fd1260c392e56c43fb6feef85ddeb85d22f/experiments/quantum-geometry/radiation-exponential-cutoff-tail/README.md) · [Strict shift convergence and balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md)

The coefficient in (3) depends on the record and its overlap with a homogeneous source. The result constrains the actual real finite-section history through a time integral at scale \(M+1\). The normalized spectral first moment controls the same weighted time integral at scale \((M+1)^2\). A record with zero first moment may still have a budget that grows at least linearly and is subquadratic. To exclude a zero spectral atom by this route would require information on the reflected finite-section trajectories at a stronger scale. For an outgoing record supported before \(s\), \(O_{b,s}^*z=0\), and (3) gives no lower bound restricted to \([s,b]\).

## Replay

Run `python3 ch39-radiation-record-occupation-budget.py`. The standard-library fixture uses the analytic diagonal generator \(A(t)=tW^2\), a nonzero phase, and both single-occupation and mixed-occupation terminal tests. It checks (1) with exact exponential formulas for the finite shifted paths and with the shift-scaled damping integral. On a single occupation the closed expressions compare the measured overlap loss with its linear time budget when the occupation is proportional to \(\sqrt{M+1}\). The exact infinite-dimensional record lower bound is (3).
