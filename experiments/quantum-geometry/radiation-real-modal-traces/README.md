# Local modal boundary distributions of the actual real radiation recurrence

Consider the unique real weak occupation-Galerkin trajectory of the one-standing-mode marked ADM radiation model, in fixed curvature oscillator coordinates at nonzero real coupling. Work on a compact time interval strictly within the first postcritical region with two separated simple unit roots and fixed bandwidth. The previous dynamic boundary analysis reconstructs its linear traces from smooth shell averages. We recover the same traces directly from the finite local transfer block at every sufficiently high occupation index, with convergence in a negative Sobolev space of time. The nonunit modes of the transfer block vanish in that topology, including after demodulation by either of the two moving characteristic phases. [Dynamic boundary tests](https://github.com/the-omega-institute/trureturing-experiments/issues/2463) · [Shell reconstruction](https://github.com/the-omega-institute/trureturing-experiments/issues/2467) · [Weak-limit uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [One-way dynamic trace](https://github.com/the-omega-institute/trureturing-experiments/issues/2486)

For a fixed smooth time mollifier the demodulated local coefficients consequently converge strongly in the time-integrated norm. For the actual weak trajectory the incoming characteristic coefficient tends to zero after this smoothing, and the outgoing coefficient tends to its corresponding smoothed boundary trace. This is a distributional local modal reconstruction. Controlling the unsmoothed quadratic occupation-shell mass requires additional time-frequency estimates.

## The local block and its transfer modes

Use the reparameterized time and generator \(A(t)\) of the complex-shift construction. In each parity \(n=2k+\varepsilon\), write
\[
 (A(t)u(t))_k=\sum_{l=-m}^{m} A_l(t,k)u_{k+l}(t),
 \qquad
 A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1),\quad m=1\ \text{or}\ 2 .
\]
The asymptotic expansions are uniform on compact time intervals, with smooth coefficients. The matrix symmetry is \(A_{-l}(t,k)=\overline{A_l(t,k-l)}\). Put
\[
 P_t(\rho)=\sum_l\alpha_l(t)\rho^l,\qquad
 p_t(\theta)=P_t(e^{i\theta}),\qquad
 Q_t(\rho)=\sum_l\beta_l(t)\rho^l.
\]
The extreme coefficient is nonzero on the chosen interval. In width two the polynomial \(\rho^mP_t(\rho)\) has four distinct nonzero roots consisting of two unit roots and a nonunit reciprocal-conjugate pair. In width one it has just the two unit roots. These properties of the actual quartic follow from the two-real-direction classification and the fixed bandwidth near the first threshold.

Label the two unit roots \(\rho_j=e^{i\theta_j(t)}\), \(j=o,i\), with \(p_t'(\theta_o)>0>p_t'(\theta_i)\), where prime on \(p_t\) denotes angular differentiation. Their real time-dependent logarithmic exponents are
\[
 \nu_j(t)=-\frac{\operatorname{Re} Q_t(\rho_j(t))+\dot\theta_j(t)}
                            {p_t'(\theta_j(t))}.
\]
Let \(\varphi_j(t,k)=\chi_0(k)\rho_j^k k^{-1+i\nu_j}\) with the fixed initial mask \(\chi_0\) from the boundary test construction, and \(R_j=(A-i\partial_t)\varphi_j\). Both families are continuous into \(\ell^2\), with uniform large-index bounds \(C/k\) and \(C(1+\log k)/k\), respectively. The time reparameterization scales the two row coefficients and angular velocity by the same positive factor, retaining the exponent formula. The scalar phase contributes only a lower-order term to the residual.

Fix a bounded weakly continuous trajectory \(u(t)\) satisfying the real finite-coordinate Schrödinger equation. In particular this includes the unique real Galerkin limit. On the open time interval let
\[
 B_j=\langle R_j,u\rangle-i\partial_t\langle\varphi_j,u\rangle
\]
in distributions. The Hilbert product is antilinear in its first variable. The actual one-way trace theorem gives \(B_i=0\) and \(B_o\in L^2_{\rm loc}\) when \(u\) is a forward weak Galerkin trajectory and the compact time interval lies strictly after its fixed source. For a backward trajectory the analogous assertion holds strictly before the source with the reversed orientation. The local reconstruction below initially applies to any bounded weak finite-test trajectory.

For \(k\ge1\) put \(z_k(t)=k u_k(t)\). For large integer \(K\), introduce the \(2m\)-component block
\[
 Z_K(t)=(z_{K+1-m},z_{K+2-m},\ldots,z_{K+m})^{\mathsf T}.
\]
For each root \(\lambda\) of \(P_t\), write \(v_\lambda(t)=(\lambda^{1-m},\lambda^{2-m},\ldots,\lambda^m)^{\mathsf T}\). The Vandermonde matrix of these columns is invertible, with smooth uniformly bounded inverse on the compact interval because the roots are nonzero and separated. Define the local modal coefficients by the exact finite linear decomposition
\[
 Z_K(t)=\sum_{\lambda} a_{\lambda,K}(t)v_\lambda(t).
\]
Each coefficient is an ordinary continuous scalar of time and is uniformly \(O(K)\), since \(u\) has bounded Hilbert norm. These are coordinates of the actual local state. No asymptotic solution expansion is imposed on it.

We prove for each unit root \(j\)
\[
 e^{-iK\theta_j(t)}K^{-i\nu_j(t)}a_{\rho_j,K}(t)
       \longrightarrow c_j(t)=\frac{B_j(t)}{i p_t'(\theta_j(t))}
                         \quad\text{in }H^{-1}_{\rm loc}\text{ in time}.
\tag{1}
\]
Here strong local convergence means the norm convergence after restriction to any compact interior time interval with tests in \(H^1_0\) there. It also holds with smooth time localization as a statement on the real line. For width two the nonunit coefficients converge to zero in the same space, both unmodulated and after multiplication by either of the moving unit-root demodulators in (1).

## Sharp-cutoff Green pairing

Let \(P_K\) be the finite projection onto parity indices \(0,\ldots,K\). The time-dependent finite test \(P_K\varphi_j\) has the exact weak identity
\[
 i\partial_t\langle P_K\varphi_j,u\rangle
   =\langle P_K R_j,u\rangle+\langle[A,P_K]\varphi_j,u\rangle .
\]
The residual is interpreted by the finite row action. The commutator has nonzero entries only near the interface. The uniform tail norms of \((1-P_K)\varphi_j\) and \((1-P_K)R_j\) are at most \(C K^{-1/2}\) and \(C(1+\log K)K^{-1/2}\), respectively. Thus integration by parts against any \(H^1_0\) time test on a fixed compact interior interval \(I\) gives
\[
 \|B_j+\langle[A,P_K]\varphi_j,u\rangle\|_{H^{-1}(I)}
               \le C_I(1+\log K)K^{-1/2}.
\tag{2}
\]
This is a sharp finite-interface identity for every sequence \(K\to\infty\).

Examine its local Green pairing. Each positive shift \(l\) crossing the upper interface corresponds to a row \(k=K+r\), \(1-l\le r\le0\). The pair of Hermitian crossing entries contributes exactly
\[
 -\overline{A_l(t,k)\varphi_j(t,k+l)}u_k
       +A_l(t,k)\overline{\varphi_j(t,k)}u_{k+l}.
\]
Using \(k=K+r\), the leading coefficients of the row and the unit-modulus tail phases, this equals
\[
 e^{-iK\theta_j}K^{-i\nu_j}
   \big(-\overline{\alpha_l}\rho_j^{-r-l}z_{K+r}
                  +\alpha_l\rho_j^{-r}z_{K+r+l}\big)
       +\text{error}.
\]
The error is bounded by \(C(|u_{K+r}|+|u_{K+r+l}|)\), uniformly on the compact time interval. Indeed all index shifts are fixed, and the relative error of each large-row coefficient, radial factor and neighboring logarithmic phase is \(O(K^{-1})\) on this finite block. When multiplied by \(z_{K+r}=O(Ku_{K+r})\), this gives the stated error. Summing the finitely many crossing rows preserves that bound.

Consequently the leading pairing is the demodulation factor
\(M_{j,K}=e^{-iK\theta_j}K^{-i\nu_j}\) times a linear functional on \(Z_K\). Its value on the exponential column \(v_\lambda\) is
\[
 G_j(\lambda)=\sum_{l=1}^m\sum_{r=1-l}^0
         (\rho_j^{-1}\lambda)^r
       (\alpha_l\lambda^l-\overline{\alpha_l}\rho_j^{-l}).
\tag{3}
\]
The root polynomial determines this pairing exactly. Set \(q=\rho_j^{-1}\lambda\). For \(q\ne1\), multiplication of the finite geometric sum by \(q-1\) yields
\[
 (q-1)G_j(\lambda)
  =q\sum_{l=1}^m
       [\alpha_l(\lambda^l-\rho_j^l)
           +\overline{\alpha_l}(\lambda^{-l}-\rho_j^{-l})]
  =q(P_t(\lambda)-P_t(\rho_j)).
\]
The roots therefore give \(G_j(\lambda)=0\) for every \(\lambda\ne\rho_j\), including both nonunit roots when present. For \(q=1\), the finite sum in each shift has length \(l\), and
\[
 G_j(\rho_j)=\sum_{l=1}^m l(\alpha_l\rho_j^l-
                            \overline{\alpha_l}\rho_j^{-l})
                      =-i p_t'(\theta_j).
\]
Thus the exact cutoff pairing isolates precisely the unit characteristic coordinate to leading order,
\[
 \langle[A,P_K]\varphi_j,u\rangle
   =-i p_t'(\theta_j) M_{j,K} a_{\rho_j,K}
                                      +e_{j,K}(t),
\]
where \(\|e_{j,K}\|_{L^2(I)}\le C_I\sum_{|r|\le m}\|u_{K+r}\|_{L^2(I)}\). This last quantity tends to zero, since the Hilbert state is bounded, each fixed-time occupation tail tends to zero, and its coordinate functions are measurable. Combining with (2) and multiplying by the smooth nonzero inverse angular derivative gives the explicit estimate
\[
 \left\| M_{j,K}a_{\rho_j,K}-\frac{B_j}{i p_t'(\theta_j)}
               \right\|_{H^{-1}(I)}
 \le C_I\left((1+\log K)K^{-1/2}
                 +\sum_{|r|\le m}\|u_{K+r}\|_{L^2(I)}\right).
\tag{4}
\]
This proves (1), including the sign and flux factor. Unlike the smooth shell average, the limit holds for each local block and the error has an explicit time norm.

## Suppression of the nonunit transfer coordinates

For width two consider its growing and decaying roots, denoted \(g(t),d(t)\). Their moduli obey uniform inequalities \(|g(t)|>1+\epsilon_0\), \(|d(t)|<1-\epsilon_0\) on the compact interval. We use the real weak recurrence directly.

The finite-coordinate Schrödinger equation gives, for large \(k\),
\[
 \sum_{l=-m}^m \alpha_l(t)z_{k+l}
       =\frac{i\dot u_k}{k}+F_k(t),
 \qquad
 |F_k(t)|\le C\sum_{|l|\le m}|u_{k+l}(t)|.
\tag{5}
\]
To check the error, divide the exact row by \(k\) and replace
\(A_l(t,k)/(k(k+l))\) by \(\alpha_l(t)\), using the uniform \(O(k^{-1})\) coefficient difference on each bounded shift. The remainder multiplied by \(z_{k+l}\) gives the asserted bound. The time derivative on the right is legitimate on each coordinate by the weak finite-row equation.

In the block layout above the constant-coefficient companion matrix \(T(t)\) shifts the first \(2m-1\) entries and solves for the last entry using \(\alpha_m\ne0\). Its eigenvectors are exactly \(v_\lambda\), with eigenvalues \(\lambda\); shifting an exponential block by one multiplies it by its root. Take \(k=K+1\) in (5). We obtain
\[
 Z_{K+1}=T(t) Z_K+E_K(t)e_{2m},\qquad
 E_K=\frac{1}{\alpha_m(t)}
        \left(\frac{i\dot u_{K+1}}{K+1}+F_{K+1}\right),
\]
where \(e_{2m}\) is the last standard basis vector. The modal projection gives
\[
 a_{\lambda,K+1}=\lambda(t)a_{\lambda,K}+f_{\lambda,K}(t),
 \qquad
 f_{\lambda,K}=c_\lambda(t)\frac{\dot u_{K+1}}{K+1}
                          +h_{\lambda,K}(t),
\]
with \(c_\lambda\) smooth bounded and \(|h_{\lambda,K}|\le C\sum_{|l|\le m}|u_{K+1+l}|\). The constants depend on the smooth inverse Vandermonde basis. At each time the growing coefficient satisfies the backward summation formula
\[
 a_{g,K}=-\sum_{n=0}^\infty g^{-n-1}f_{g,K+n}.
\tag{6}
\]
For example iterate the recurrence through \(N\) later indices and divide by \(g^N\); the terminal term tends uniformly to zero since each coefficient is at most \(C(K+N)\) and the growth is exponential. The finite-coordinate derivative bound from the exact row is polynomial in \(k\), so the series is absolutely convergent for each \(K,t\) and uniformly on the compact time interval. Similarly the decaying coefficient for a fixed sufficiently large initial index \(K_0\) is
\[
 a_{d,K}=d^{K-K_0}a_{d,K_0}
            +\sum_{n=K_0}^{K-1}d^{K-1-n}f_{d,n}.
\tag{7}
\]

Here are estimates that also permit moving demodulation by either unit root. Choose \(0<q<1\) with \(|g|^{-1},|d|\le q\) uniformly, and consider either \(M_{j,K}=e^{-iK\theta_j}K^{-i\nu_j}\) or the constant multiplier one. Its time derivative is uniformly \(O(1+K+\log K)\). The factors \(g^{-n-1}\), and their time derivatives, are bounded by \(C(n+1)q^n\), since \(g\) is smooth and nonzero. Test (6), after multiplication by \(M_{j,K}\), against a time function of \(H^1_0(I)\) norm at most one. Integrate the derivative term in \(f\) by parts. The inverse index factor \((K+n+1)^{-1}\) absorbs the derivative of the demodulator. The time derivative of the geometric factor costs at most \(C(n+1)q^n\), also absorbed by that denominator. Terms with the derivative of the time test obey the same bound. The contribution of \(h_{g,K+n}\) is bounded directly. We obtain
\[
 \|M_{j,K}a_{g,K}\|_{H^{-1}(I)}
       \le C_I\sum_{n\ge0} q^n(1+n)\!
                   \sum_{|l|\le m}\|u_{K+n+1+l}\|_{L^2(I)} .
\]
The right side tends to zero, because all the coordinate norms beyond any large occupation radius tend uniformly to zero as a family of indices. This follows by comparison with the full integrated occupation tail norm, which tends to zero by dominated convergence.

For (7), separate indices \(n\ge K/2\) and \(n<K/2\). On the first range the divisor \(n+1\) absorbs the demodulator derivative, and the derivatives of \(d^{K-1-n}\) are bounded by \(C(1+K-n)q^{K-2-n}\), using the uniform nonzero modulus of \(d\). As for the growing contribution, the sum there is bounded by a geometric weighted sum of the large occupation coordinate norms, tending to zero. On the earlier range the factor has exponential decay in \(K\), which absorbs the polynomial factors from time derivatives, the inverse index bound and the finite number of summands. The fixed initial term also decays exponentially in norm. In particular, after enlarging constants and replacing the geometric parameter by a slightly larger value in \((0,1)\) if needed, the estimate has the form
\[
 \|M_{j,K}a_{d,K}\|_{H^{-1}(I)}
  \le C_I\left((1+K)^2 q^{K/2}
       +\sum_{n=\lceil K/2\rceil}^{K-1}
              (1+K-n)q^{K-1-n}
                 \sum_{|l|\le m}\|u_{n+1+l}\|_{L^2(I)}\right).
\]
The first term includes all early rows and the fixed initial block. Both terms tend to zero. Thus \(\|M_{j,K}a_{d,K}\|_{H^{-1}(I)}\to0\). The unmodulated conclusion is obtained with the constant multiplier one. This establishes the assertion for both nonunit coordinates. No condition on their initial modal values or instantaneous maximal-domain boundary data was needed.

## Strong recovery after time smoothing

The preceding limits can be interpreted on a smaller compact interval inside \(I\) by a smooth compactly supported time convolution of fixed width \(\epsilon\). Such a convolution maps \(H^{-1}(I)\) boundedly to \(L^2\) on the smaller interval when its kernel never reaches the endpoints of \(I\). This follows by testing in the definition of the negative Sobolev norm, or by the bounded Fourier multipliers of a compactly supported smooth kernel after time localization. Denote the convolution by \(S_\epsilon\). For either unit root we obtain
\[
 S_\epsilon(M_{j,K}a_{\rho_j,K})\longrightarrow S_\epsilon c_j
                                     \quad\text{strongly in }L^2_t .
\]
The analogous smoothed nonunit coefficients tend strongly to zero, including after either unit-root demodulation. For a forward actual Galerkin trajectory the one-way trace theorem makes \(c_i=0\), while \(c_o\in L^2_{\rm loc}\). Taking the time smoothing width to zero after the occupation limit gives convergence to these actual trace functions in the iterated sense. The result holds separately on each parity. A backward trajectory has the reversed orientation by time reversal.

These local modal limits rule out a contribution of the nonunit directions to any such linearly smoothed local readout. They also replace an averaged shell readout of the two moving unit phases by a pointwise-in-occupation Fourier decomposition on the exact transfer block. The strong negative-time-Sobolev estimates permit time oscillations that can remain nonzero in the unsmoothed quadratic occupation-shell mass. A uniform estimate excluding that time-frequency defect is needed for the unconditional norm reconstruction of the real trajectory.


## Replay

The accompanying Python probe uses the pinned dynamic-boundary coefficient script. It checks all four transfer roots of the actual width-two quartic at a representative postcritical time. The companion acts on the four exact exponential columns by their respective root factors, and the finite Green functional (3) gives zero on each distinct root with the diagonal value fixed by the angular derivative. These identities are tested in high-precision arithmetic. A synthetic local block containing all four modes then tests the sharp commutator of the actual finite shift entries at increasing occupation indices in both parities. Its discrepancy decreases from about $0.0174$ and $0.0147$ to less than $2\times10^{-6}$. The numerical block is a diagnostic of the local projection and coefficients. The strong negative-Sobolev convergence follows from the real weak finite-test identity and the geometric transfer estimates.
