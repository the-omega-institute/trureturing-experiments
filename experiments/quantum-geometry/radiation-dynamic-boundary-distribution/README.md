# Dynamic boundary distributions and occupation-shell flux for the radiation quartic

Use the actual one-standing-mode quartic of the inversion-even marked ADM radiation model, with its positive free oscillator and pure degree-four Wick term, in the fixed linear curvature oscillator chart at nonzero real coupling. Consider a compact time interval strictly within the first postcritical regime and sufficiently close to its first threshold \(X_1\), where \(X=N_{\rm wave}^2t^2\). The occupation characteristic polynomial has two simple unit roots and, in the width-two recurrence, a nonunit reciprocal-conjugate pair. The exact frozen characteristic coefficients and their uniform asymptotic branches are those of the earlier autonomous wall analysis. [One-mode classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Occupation-wall analysis](https://github.com/the-omega-institute/trureturing-experiments/blob/b90a5b6188ce1cc11461768253736d0da2fe96ce/experiments/quantum-geometry/radiation-occupation-wall/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2463)

A time-dependent oscillatory occupation tail gives an exact test vector with a square-summable Schrödinger residual. Testing the finite Galerkin equations against its truncation produces a boundary distribution on the terminal occupation rows. These distributions have limits along every joint weak Galerkin subsequence, with explicit negative Sobolev time regularity. A separate exact identity gives the squared norm change of any weak solution as an integrated limit of occupation-shell flux. In particular a scaled time-integrated shell mass condition suffices for norm preservation without assuming that the state has a square-integrable instantaneous generator image.

The boundary distributions are linear in the state. The norm-flux identity is quadratic in the state. Establishing a relation between the incoming and outgoing distributions that would identify the actual nonautonomous weak limit remains open.

## Occupation recurrence and the moving tail

Work on one parity sector \(n=2k+\varepsilon\), where \(\varepsilon\in\{0,1\}\), \(k\in\mathbb N_0\), and the Hilbert space is \(\ell^2\). Let \(J(t)\) be the symmetric finite-span expression
\[
 (J(t)u)_k=\sum_{j=-m}^{m} A_j(t,k)u_{k+j},\qquad
 A_{-j}(t,k)=\overline{A_j(t,k-j)} .
\]
Terms at negative indices are absent. The half-bandwidth \(m\) is at most two. On the compact time interval \(I\) under consideration take the bandwidth to be fixed, with its extreme quartic harmonic nonzero. This is possible on a sufficiently short punctured postcritical interval by analyticity of the principal symbol in the fixed curvature chart, using width one when the outer harmonic vanishes identically. The quartic Wick products give
\[
 A_j(t,k)=\alpha_j(t)k^2+\beta_j(t)k+O(1)
\]
uniformly in \(t\), with smooth coefficients. In particular all entries are bounded by \(C(k+1)^2\). Write
\[
 P_t(\rho)=\sum_j\alpha_j(t)\rho^j,\qquad
 Q_t(\rho)=\sum_j\beta_j(t)\rho^j,\qquad
 p_t(\theta)=P_t(e^{i\theta}).
\]
The angular function \(p_t\) is real. On \(I\) its two unit-root angles \(\theta_\ell(t)\) have smooth real lifts, with nonzero \(p_t'(\theta_\ell)\); a prime on \(p_t\) denotes differentiation in its angle. The following construction applies to either unit root, denoted \(\rho_\ell(t)=e^{i\theta_\ell(t)}\).

At a fixed time its frozen leading branch is \(\rho_\ell^k k^{-1+i\mu_\ell}\), where
\[
 \mu_\ell(t)=-\frac{\operatorname{Re}Q_t(\rho_\ell)}{p_t'(\theta_\ell)}.
\]
The real power \(-1\) is fixed by matrix symmetry. Indeed
\[
 \beta_{-j}=\overline{\beta_j}-2j\overline{\alpha_j},\qquad
 Q_t(\rho_\ell)-\overline{Q_t(\rho_\ell)}
        =2\rho_\ell P_t'(\rho_\ell)=-2i p_t'(\theta_\ell).
\]
Define the moving logarithmic exponent
\[
 \nu_\ell(t)=\mu_\ell(t)-\frac{\dot\theta_\ell(t)}{p_t'(\theta_\ell(t))}.
\]
This exponent incorporates the time derivative of the occupation characteristic phase. Let \(\chi_0(k)\) be a fixed real cutoff equal to zero on a finite initial block and one at all sufficiently large indices. Define
\[
 \varphi_\ell(t,k)=\chi_0(k)\rho_\ell(t)^k k^{-1+i\nu_\ell(t)}
\]
with its zero initial values interpreted directly. The map \(t\mapsto\varphi_\ell(t)\) is continuous into \(\ell^2\), by pointwise continuity and domination by \(C/(1+k)\).

The formal residual of this vector is
\[
 r_\ell(t,k)=(J(t)-i\partial_t)\varphi_\ell(t,k).
\]
For all large \(k\), the expansion of \(\varphi_\ell(t,k+j)/\varphi_\ell(t,k)\) at fixed \(j\) gives the relative spatial coefficients
\[
 k^2P_t(\rho_\ell)
    +k\big(Q_t(\rho_\ell)+(-1+i\nu_\ell)\rho_\ell P_t'(\rho_\ell)\big)
    +O(1).
\]
The first term vanishes. The matrix symmetry relation gives the second coefficient as \(k(\operatorname{Re}Q_t(\rho_\ell)+p_t'(\theta_\ell)\nu_\ell)\), which is \(-k\dot\theta_\ell\). The time derivative satisfies
\[
 i\partial_t\varphi_\ell
       =(-k\dot\theta_\ell-\dot\nu_\ell\log k)\varphi_\ell.
\]
The leading relative order \(k\) is therefore canceled exactly. Uniform smoothness and simple-root separation on \(I\) give
\[
 |r_\ell(t,k)|\le C\,\frac{1+\log k}{k}\qquad(k\ \text{large},\ t\in I).
\]
All rows in the finite cutoff region are continuous in \(t\). It follows that \(r_\ell\) is a continuous \(\ell^2\)-valued function with uniformly bounded norm on \(I\). The estimate is for the residual of the actual recurrence, since its coefficients have uniform \(O(1)\) subleading errors. It does not require an exact time-dependent eigenfunction or a convergent asymptotic solution series. In general the separate vectors \(J(t)\varphi_\ell\) and \(\partial_t\varphi_\ell\) are not square summable.

## Finite-section boundary identity

Let \(P_K\) denote the projection onto indices \(0,\ldots,K\) in this parity, and let \(J_K(t)=P_K J(t) P_K\) with zero exterior operator. The finite propagators are unitary. Fix a source vector and source time, and let \(u_K(t)\) denote its retained evolving vector. The retained initial vector can be its \(P_K\) projection, so the norm of \(u_K\) is bounded uniformly in \(K,t\). A fixed exterior initial tail tends to zero in \(\ell^2\) as \(K\to\infty\), so removing that tail has no effect on the weak limiting propagation.

With the Hilbert product antilinear in its first argument, put
\[
 a_{\ell,K}(t)=\langle P_K\varphi_\ell(t),u_K(t)\rangle,\qquad
 m_{\ell,K}(t)=P_K J(t)(1-P_K)\varphi_\ell(t),\qquad
 B_{\ell,K}(t)=\langle m_{\ell,K}(t),u_K(t)\rangle.
\]
Only the last \(m\) retained rows can be nonzero in \(m_{\ell,K}\), since the matrix has bandwidth \(m\). Their entries are \(O(1+K)\) uniformly, from an \(O(K^2)\) matrix coefficient times an omitted tail entry \(O(K^{-1})\). These vectors are well defined by the finite-band expression even if the full spatial image of \(\varphi_\ell\) is outside \(\ell^2\).

The finite Schrödinger equation \(i\dot u_K=J_Ku_K\) gives the exact identity
\[
 i\,\frac{d}{dt}a_{\ell,K}
 =\langle J_KP_K\varphi_\ell-iP_K\partial_t\varphi_\ell,u_K\rangle
 =\langle P_K r_\ell,u_K\rangle-B_{\ell,K}.
\]
In the first equality, the contribution \(i\langle P_K\partial_t\varphi_\ell,u_K\rangle\) is \(\langle-iP_K\partial_t\varphi_\ell,u_K\rangle\) by antilinearity. The second equality follows from the definition of the missing action at the wall. Thus the distribution \(B_{\ell,K}\) is determined by the evolving state and the explicit tail and residual.

The finite identity bounds \(B_{\ell,K}\) in local \(H^{-1}\) in time independently of \(K\), since \(a_{\ell,K}\) and \(\langle P_Kr_\ell,u_K\rangle\) are bounded functions. Stronger estimates will follow using a smooth occupation cutoff.

## Boundary distributions of joint weak limiting dynamics

By the earlier joint weak Galerkin compactness result, any sequence of hard occupation cutoffs tending to infinity has a further subsequence along which the propagator matrix elements converge uniformly on compact two-time squares. Fix one such subsequence and source time and vector. Let \(u(t)\) be its weak limiting trajectory, so \(\|u(t)\|\) is bounded and \(u(t)\) is weakly continuous. It satisfies the forward Schrödinger identity on every finite occupation test. [Joint weak Galerkin dynamics](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

The functions \(\varphi_\ell(t)\) and \(r_\ell(t)\) have compact images in \(\ell^2\) on the compact time interval by their strong continuity. Therefore the uniform weak convergence on fixed tests extends to testing against either of these time-varying vectors. This follows by taking finite nets in their images and using the uniform norm bounds on the states. The projection tails of these tests also tend uniformly to zero by compactness. We obtain uniform scalar convergence
\[
 a_{\ell,K}(t)\longrightarrow
 a_\ell(t):=\langle\varphi_\ell(t),u(t)\rangle,\qquad
 \langle P_Kr_\ell(t),u_K(t)\rangle
      \longrightarrow\langle r_\ell(t),u(t)\rangle .
\]
Consequently the linear boundary quantities have a distributional limit:
\[
 B_{\ell,K}\longrightarrow B_\ell
   :=\langle r_\ell,u\rangle-i\partial_t a_\ell .
\]
The convergence follows by testing the exact finite identity against compactly supported smooth functions of time and integrating the derivative by parts. The limit is defined for each unit direction of the actual quartic and each selected weak trajectory. No instantaneous maximal-domain assumption is needed to form it.

In particular \(B_\ell=0\) is exactly the condition that the weak dynamical identity extends to this moving-tail test in the form \(i\partial_t a_\ell=\langle r_\ell,u\rangle\). This is a linear distributional condition. Additional boundary relations would be needed to make it a norm or domain selection rule.

## Time regularity from smooth occupation tests

Choose a real smooth compactly supported cutoff \(\chi\) on the nonnegative half-line which equals one on \([0,1]\), vanishes on \([2,\infty)\), and satisfies \(0\le\chi\le1\). For \(L\ge1\) put \(\chi_L(k)=\chi(k/L)\) and \(\varphi_{\ell,L}=\chi_L\varphi_\ell\). Uniformly in time,
\[
 \|\varphi_\ell-\varphi_{\ell,L}\|\le C L^{-1/2}.
\]
The residual of the finite test is
\[
 (J-i\partial_t)\varphi_{\ell,L}
       =\chi_L r_\ell+[J,\chi_L]\varphi_\ell .
\]
Every nonzero commutator row lies in a shell of indices of order \(L\) with a bounded enlargement by the bandwidth. On these rows
\(|A_j(k)|\le C L^2\), \(|\chi_L(k+j)-\chi_L(k)|\le C/L\), and \(|\varphi_\ell(k+j)|\le C/L\). Thus each row is \(O(1)\), with \(O(L)\) rows in the shell, yielding
\[
 \|(J-i\partial_t)\varphi_{\ell,L}\|\le C(1+\sqrt L).
\]
All constants may be chosen uniformly over the compact time interval. The finite-test identity for \(u(t)\) applies to this time-dependent finite vector by the product rule on its finitely many coordinates:
\[
 i\frac{d}{dt}\langle\varphi_{\ell,L},u\rangle
      =\langle(J-i\partial_t)\varphi_{\ell,L},u\rangle.
\]
Hence the truncated scalar has Lipschitz constant at most \(C(1+\sqrt L)\), using the norm bound of the weak solution. Together with the uniform test approximation this gives
\[
 |a_\ell(t+h)-a_\ell(t)|
       \le C(L^{-1/2}+|h|(1+\sqrt L)).
\]
For small nonzero \(h\), choose \(L\) of order \(|h|^{-1}\). It follows that \(a_\ell\) is \(1/2\)-Hölder continuous on the time interval. Since \(\langle r_\ell,u\rangle\) is a bounded continuous scalar, the limiting boundary distribution satisfies
\[
 B_\ell\in H^{-1/2-\eta}_{\rm loc}(I)
                 \qquad\text{for every }\eta>0 .
\]
Indeed a bounded \(C^{1/2}\) function belongs locally to \(H^s\) for every \(0<s<1/2\), by the fractional difference-quotient seminorm
\(\iint |a(t)-a(s)|^2/|t-s|^{1+2s}\,dt\,ds\). Its distributional derivative then belongs locally to \(H^{s-1}\). Multiplying by a smooth time cutoff makes this argument on a fixed finite interval and avoids endpoint extension issues.

There is also a uniform finite-section estimate, despite the sharp occupation wall. The exact finite identity gives \(|a_{\ell,K}'|\le C(1+K)\). For \(L\) with the support of \(\varphi_{\ell,L}\) and its bandwidth enlargement inside the retained interval, the previous smooth-test estimates apply to \(u_K\) uniformly:
\[
 |a_{\ell,K}(t+h)-a_{\ell,K}(t)|
       \le C(L^{-1/2}+|h|(1+\sqrt L)).
\]
Here the uniform approximation follows by applying \(P_K\) to the tail difference. The support condition ensures the finite matrix acts on \(\varphi_{\ell,L}\) as the full matrix, so no terminal missing action appears in that identity.

For sufficiently small \(h\), use the following choices. If \(K\) is at least a sufficiently large constant times \(|h|^{-1}\), choose \(L\) of order \(|h|^{-1}\) and obtain a bound \(C|h|^{1/2}\). If \(K\) lies between a fixed positive multiple of \(|h|^{-2/3}\) and that larger \(|h|^{-1}\) bound, take \(L\) of order \(K\) with small enough proportionality constant, yielding \(C(|h|^{1/3}+|h|^{1/2})\). For \(K\) below the \(|h|^{-2/3}\) range, use \(|a_{\ell,K}'|\le C(1+K)\) directly, giving \(C|h|^{1/3}\). All sufficiently small bounded \(K\) can be included by enlarging the constant. Thus the finite scalars are uniformly \(1/3\)-Hölder continuous. In particular
\[
 \sup_K\|B_{\ell,K}\|_{H^{-2/3-\eta}_{\rm loc}(I)}<\infty
                         \qquad\text{for every }\eta>0
\]
in the sense of any fixed compactly supported smooth time localization. This follows by the same fractional seminorm estimate for \(a_{\ell,K}\) and the bounded residual term. The stronger \(1/2\)-Hölder bound above holds for the limiting scalar through its full weak equation. No optimality of the two regularity exponents is asserted.

One direct sufficient condition for \(B_\ell=0\) is
\[
 (1+K)\int_I\|P_{\rm edge,K}u_K(t)\|\,dt\longrightarrow0
\]
along the chosen subsequence, where \(P_{\rm edge,K}\) projects onto the last \(m\) retained rows. This condition uses the explicit \(O(1+K)\) missing-action bound, giving \(B_{\ell,K}\to0\) in \(L^1\). It is a condition on linear boundary testing. By itself it does not establish squared norm conservation.

## Exact integrated norm-flux identity

Let \(u(t)\) be any bounded weak solution on finite occupation tests, including a selected Galerkin weak trajectory. Define a smooth partial mass
\[
 E_L(t)=\sum_{k\ge0}\chi_L(k)|u_k(t)|^2
\]
with the cutoff used above, chosen nonincreasing. Only finitely many coordinates enter this expression. Those coordinates are continuously differentiable by the finite-test Schrödinger equations, since each row acts on finitely many continuous coordinates.

Combining each matrix entry with its adjoint gives the exact weighted probability balance
\[
 E_L(t)-E_L(s)=\int_s^t {\cal F}_L(r)\,dr,\qquad
 {\cal F}_L(r)=
 2\,\operatorname{Im}\sum_{j>0,k\ge0}
       (\chi_L(k)-\chi_L(k+j))
           \overline{u_k(r)}A_j(r,k)u_{k+j}(r).
\]
Indeed for \(\dot u_k=-i\sum_jA_j(k)u_{k+j}\), the contribution to the mass derivative is \(2\operatorname{Im}(\chi_L(k)\bar u_k A_j(k)u_{k+j})\). The opposite edge cancels its imaginary value except for the difference of the two weights. Diagonal entries are real and contribute zero.

For large \(L\) the summands are supported in the occupation shell \([L-m,2L+m]\) and satisfy
\[
 |{\cal F}_L(r)|
   \le C L\|P_{{\rm shell},L}u(r)\|^2,
\]
where the shell projection includes this bandwidth enlargement. This follows from \(|\chi_L(k)-\chi_L(k+j)|\le C/L\), \(|A_j(k)|\le C L^2\) on these edges, and the inequality \(2|u_k u_{k+j}|\le |u_k|^2+|u_{k+j}|^2\) summed over the fixed number of shifts. For each fixed endpoint \(r\), \(E_L(r)\to\|u(r)\|^2\) by dominated convergence in the occupation sum. We obtain the exact endpoint identity
\[
 \|u(t)\|^2-\|u(s)\|^2
       =\lim_{L\to\infty}\int_s^t {\cal F}_L(r)\,dr .
\]
Thus vanishing integrated signed shell flux is necessary and sufficient for norm preservation between those times. It is a squared-state flux and includes possible cancellation between directions and times. Unlike the earlier linear boundary distributions, it does not require a moving asymptotic test vector.

A sufficient absolute control for norm preservation throughout an interval \(I\) is
\[
 \liminf_{L\to\infty} L\int_I
                     \|P_{{\rm shell},L}u(r)\|^2\,dr=0.
\]
To see this, choose a sequence of \(L\)'s along which the displayed scaled shell mass tends to zero and apply the absolute flux bound to any subinterval. The exact endpoint identity holds in the full \(L\) limit, so it holds with the same value along this sequence. The norm difference on every subinterval is then zero.

This condition can be tested on the finite Galerkin paths. Along a selected weak subsequence, for each fixed \(L\) the finite shell projection of the retained vectors converges in norm uniformly in time to that of \(u\), because the projection has finite rank and the weak matrix convergence is uniform. Consequently it is sufficient that
\[
 \liminf_{L\to\infty} L\,
   \limsup_{K\to\infty}\int_I
            \|P_{{\rm shell},L}u_K(r)\|^2\,dr=0
\]
along the chosen subsequence, with the cutoff limit inside and the shell radius limit outside. For instance, the inner limit already exists for each fixed shell under the selected joint weak convergence. This criterion excludes norm loss for the path with its given initial data. If it holds for dense families of input vectors and source-to-target paths in both time directions, then all norm deficits of the joint weak limiting operator family vanish. The adjoint symmetry and composition-defect bound of the prior Galerkin theorem then make that family a unitary two-time propagator.

All the statements apply separately to the two parity sectors of the radiation quartic. The full Hilbert space is their direct sum. Uniform time-integrated control of the actual high occupation shells, or a limiting relation between the outgoing and incoming dynamic boundary distributions, remains to be established for the hard cutoff. The current result gives explicit linear boundary tests and an independent quadratic norm-flux criterion directly for the actual finite and weak limiting recurrence.

## Replay

Run `python3 ch39-radiation-dynamic-boundary-distribution.py` with mpmath. The fixture uses the actual radiation quartic table at $N_{\rm wave}=1$, overall canonical quartic factor $K=1/2$, and $t=0.3335$. It differentiates the simple angular roots implicitly and compares the exact Wick matrix action on the frozen and dynamic test tails, including the total time derivative of each logarithmic exponent. At parity index $10^8$, the frozen-residual magnitudes are approximately 1.28825 and 0.23140 for the two directions, close to their respective angular speed magnitudes 1.29219 and 0.22339. The corresponding dynamic-residual magnitudes are approximately 0.00304 and 0.00813 in both parity sectors. The calculation evaluates individual recurrence entries at high precision, without allocating a matrix of this size. The residual estimate and norm-flux identities above are analytic statements.
