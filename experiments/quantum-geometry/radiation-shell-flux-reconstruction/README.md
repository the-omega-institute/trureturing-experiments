# Reconstruction of occupation flux from two dynamic boundary traces

Consider the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in the fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at nonzero real coupling. Use a compact time interval strictly within the first postcritical regime, sufficiently close to its first threshold \(X_1\). Its parity occupation recurrence has two simple unit roots with opposite flux and, in the width-two case, a nonunit reciprocal-conjugate pair. The dynamic boundary distributions and the exact occupation-shell norm balance of the preceding experiments apply to this interval. [Occupation wall](https://github.com/the-omega-institute/trureturing-experiments/blob/b90a5b6188ce1cc11461768253736d0da2fe96ce/experiments/quantum-geometry/radiation-occupation-wall/README.md) · [Dynamic boundary tests and shell flux](https://github.com/the-omega-institute/trureturing-experiments/issues/2463) · [Demodulated shell traces and dynamic wall relation](https://github.com/the-omega-institute/trureturing-experiments/issues/2465) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2467)

For a fixed bounded weak trajectory, a weighted orthogonal projection onto the two moving unit-root oscillations gives a measurable criterion for reconstruction of the quadratic probability flux from the linear boundary distributions. The criterion consists of a saturation of the integrated weighted shell mass by its two trace amplitudes. Equivalently, the demodulated shell means are strongly precompact in \(L^2\) in time and the integrated error of their two-dimensional shell projection tends to zero. Under either condition the boundary distributions are \(L^2\) functions of time and the norm balance is exactly the difference between incoming and outgoing squared trace magnitudes with the correct characteristic flux weights.

The hypotheses concern the particular weak trajectory. Establishing them for the actual Galerkin limit remains open. Combined with the separate compactness criterion for the finite outgoing wall distribution, the result gives a conditional forward dissipative norm balance.

## Recurrence and linear trace reconstruction

Work on one parity sector \(n=2k+\varepsilon\), \(\varepsilon\in\{0,1\}\), with \(k\ge0\). The symmetric expression acts as
\[
 (J(t)u)_k=\sum_{l=-m}^m A_l(t,k)u_{k+l},\qquad
 A_{-l}(t,k)=\overline{A_l(t,k-l)},\qquad m=1\ \text{or}\ 2 .
\]
Terms below \(k=0\) are absent. On the chosen compact time interval \(I\), the matrix entries obey
\[
 A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1)
\]
uniformly as \(k\to\infty\). All coefficient functions are smooth there. The bandwidth is fixed, with its extreme principal coefficient nonzero. Set
\[
 P_t(\rho)=\sum_l\alpha_l(t)\rho^l,\qquad
 Q_t(\rho)=\sum_l\beta_l(t)\rho^l,\qquad p_t(\theta)=P_t(e^{i\theta}).
\]
The angular function \(p_t\) is real. Its two unit-root angles have smooth lifts \(\theta_o(t),\theta_i(t)\), with \(\rho_j(t)=e^{i\theta_j(t)}\), \(j=o,i\). Label them by \(p_t'(\theta_o)>0>p_t'(\theta_i)\), where the prime denotes angular differentiation. A normalized stationary scalar tail at direction \(j\) has outgoing partial-mass derivative \(-p_t'(\theta_j)|c_j|^2\).

Use the dynamic logarithmic exponents of the prior boundary calculation
\[
 \nu_j(t)=-\frac{\operatorname{Re}Q_t(\rho_j(t))+\dot\theta_j(t)}
                       {p_t'(\theta_j(t))}.
\]
They are real and uniformly bounded on \(I\). With a fixed initial cutoff \(\chi_0(k)\) that equals one for all sufficiently large indices and vanishes on a finite initial block, let
\[
 \varphi_j(t,k)=\chi_0(k)\rho_j(t)^k k^{-1+i\nu_j(t)},\qquad
 r_j(t)=(J(t)-i\partial_t)\varphi_j(t).
\]
Both vectors are continuous into \(\ell^2\), since the residual satisfies the uniform large-index bound \(C(1+\log k)/k\). The leading relative term of order \(k\) in the recurrence has been canceled by the derivative of the moving root phase.

Let \(u:I\to\ell^2\) be a bounded weakly continuous finite-test solution. In particular, for every finitely supported test \(\phi\),
\[
 i\partial_t\langle\phi,u(t)\rangle=\langle J(t)\phi,u(t)\rangle
\]
on \(I^\circ\), using the inner product antilinear in its first argument. The selected weak Galerkin trajectories of the previous existence result are examples. [Joint weak Galerkin dynamics](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

The linear boundary distribution of this trajectory is
\[
 B_j=\langle r_j,u\rangle-i\partial_t\langle\varphi_j,u\rangle .
\]
Fix a smooth nonincreasing real cutoff \(\chi\) on the nonnegative half-line, equal to one on \([0,1]\), equal to zero on \([2,\infty)\), with \(0\le\chi\le1\). Write \(\chi_L(k)=\chi(k/L)\) for a positive integer radius \(L\). Define the nonnegative weights
\[
 w_L(k)=-\frac{\chi'(k/L)}{L},
\]
extended by zero away from the shell \([L,2L]\). Set \(z_k(t)=k u_k(t)\) for \(k\ge1\), and define the two unit-modulus sequences
\[
 e_{j,k}(t)=\rho_j(t)^k k^{i\nu_j(t)}.
\]
The demodulated shell means and weighted shell mass are
\[
 C_{j,L}(t)=\sum_{k\ge1} w_L(k)\overline{e_{j,k}(t)}\,z_k(t),
 \qquad
 M_L(t)=\sum_{k\ge1} w_L(k)|z_k(t)|^2.
\]
All sums are finite at each \(L\). The choice of \(w_L\) makes \(\sum_k w_L(k)\to1\). All time integrals below are with respect to Lebesgue measure.

The preceding dynamic wall calculation establishes
\[
 C_{j,L}\longrightarrow c_j:=\frac{B_j}{i p_t'(\theta_j)}
                 \quad\text{in }\mathcal D'(I^\circ).
\]
For clarity, this convergence follows by testing with \(\chi_L\varphi_j\). The leading row of \([J,\chi_L]\varphi_j\) is
\(-i p_t'(\theta_j)\chi'(k/L)(k/L)e_{j,k}\), with a uniform \(O(L^{-1})\) error on a shell of \(O(L)\) rows. Its pairing with \(u\) is therefore \(-i p_t'(\theta_j)C_{j,L}+O(L^{-1/2})\). The exact finite-test identity gives the claimed distribution limit because the truncated test and residual converge strongly and uniformly in time. This argument identifies the amplitudes without assuming an instantaneous maximal-domain asymptotic expansion of \(u(t)\).

## Orthogonal projection on the two moving oscillations

At fixed \(L,t\), use the weighted finite shell scalar product
\[
 \langle f,g\rangle_{w_L}=\sum_{k\ge1}w_L(k)\overline{f_k}g_k .
\]
This is a Hilbert space on the coordinates with positive weights. The two moving columns have the \(2\times2\) Gram matrix \(G_L(t)\) with entries
\[
 (G_L)_{j\ell}=\sum_{k\ge1}
        w_L(k)\overline{e_{j,k}(t)}e_{\ell,k}(t),\qquad j,\ell\in\{o,i\}.
\]
The diagonal is \(s_L=\sum_k w_L(k)\to1\) by a Riemann sum. The off-diagonal is \(O(L^{-1})\) uniformly in time. In fact it has a factor
\[
 (\overline{\rho_j}\rho_\ell)^k k^{i(\nu_\ell-\nu_j)}
 \qquad(j\ne\ell).
\]
The two distinct unit roots have a uniform separation, so the partial sums of the first factor have a uniform bound. The remaining sequence \(w_L(k) k^{i(\nu_\ell-\nu_j)}\) has supremum \(O(L^{-1})\) and total variation \(O(L^{-1})\), since \(w_L(k+1)-w_L(k)=O(L^{-2})\) and the neighboring logarithmic power ratios differ from one by \(O(L^{-1})\) on the shell. Finite summation by parts gives the asserted off-diagonal estimate. Thus \(G_L\to I_2\) uniformly on \(I\) and is uniformly invertible for large \(L\).

View \(C_L=(C_{o,L},C_{i,L})^{\mathsf T}\) as a column. If \(E_L\) denotes the map taking a coefficient vector to the linear combination of the two moving columns in the weighted shell, then \(E_L^*z=C_L\) and \(E_L^*E_L=G_L\). The weighted orthogonal projection therefore has coefficients \(\widehat c_L=G_L^{-1}C_L\). Its exact projected mass and squared approximation error are
\[
 \|\operatorname{proj}_{\operatorname{ran}E_L} z\|_{w_L}^2
                  = C_L^*G_L^{-1}C_L,\qquad
 D_L(t):=M_L(t)-C_L(t)^*G_L(t)^{-1}C_L(t)
                 =\|z-E_L\widehat c_L\|_{w_L}^2\ge0 .
\]
The identity holds at every time for all sufficiently large \(L\), with the zero-weight shell coordinates omitted. The two-column fit and the difference \(D_L\) can be evaluated from the actual occupation vector.

## Equivalent saturation criteria

Consider any sequence \(L\to\infty\) along which the following hypotheses will be tested. All limits in this section are along that same sequence and for the same fixed trajectory \(u(t)\).

First suppose that \(\int_I M_L(t)\,dt\) is bounded along the sequence. The projection inequality and \(G_L\to I_2\) imply boundedness of \(C_L\) in \(L^2(I;\mathbb C^2)\). Its unique distributional limit in the interior is \(c=(c_o,c_i)\). Every weak \(L^2\) cluster point represents this same distribution, because compactly supported smooth time tests separate \(L^2\) functions. Therefore \(c\in L^2(I;\mathbb C^2)\) with its interior distribution representative and \(C_L\rightharpoonup c\) weakly in \(L^2(I;\mathbb C^2)\). In particular \(B_j=i p_t'(\theta_j)c_j\) is an \(L^2\) function of time. The projection inequality and weak lower semicontinuity give
\[
 \liminf_{L\to\infty}\int_I M_L(t)\,dt
     \ \ge\ \|c\|_{L^2(I;\mathbb C^2)}^2 .
\]

The following three conditions are equivalent on the selected sequence.

1. The integrated shell masses are bounded and saturate the limiting trace masses:
   \[
    \int_I M_L(t)\,dt\longrightarrow
                 \|c_o\|_{L^2(I)}^2+\|c_i\|_{L^2(I)}^2,
    \qquad c_j=B_j/(ip_t'(\theta_j)).
   \]

2. The demodulated means \(C_L\) are strongly precompact in \(L^2(I;\mathbb C^2)\), and their exact integrated projection defect vanishes:
   \[
    \int_I\big(M_L(t)-C_L(t)^*G_L(t)^{-1}C_L(t)\big)\,dt\longrightarrow0 .
   \]

3. There are coefficients \(c_o,c_i\in L^2(I)\) whose two-ray weighted shell residual vanishes:
   \[
    \int_I\sum_{k\ge1}w_L(k)
       \left|k u_k(t)-\sum_{j=o,i}c_j(t)e_{j,k}(t)\right|^2dt
        \longrightarrow0 .
   \]
   In this condition the coefficients must equal the reconstructed distributional amplitudes \(B_j/(ip_t'(\theta_j))\).

To prove that condition 1 implies condition 2, use
\[
 \int_I C_L^*G_L^{-1}C_L\le\int_I M_L
\]
and \(G_L^{-1}\to I_2\) uniformly. Thus \(\limsup\|C_L\|_{L^2}^2\le\|c\|_{L^2}^2\). The already established weak \(L^2\) limit improves to strong convergence, by convergence of norms in a Hilbert space. Subtracting the two integrated limits gives the vanishing projection defect.

Under condition 2 every strongly convergent subsequence of \(C_L\) has the same distributional limit \(c\), so precompactness gives strong convergence of the entire sequence to \(c\). The convergence \(G_L^{-1}\to I_2\) makes \(\widehat c_L\to c\) strongly in \(L^2(I;\mathbb C^2)\). The weighted norm of the difference between its fitted tail and the fixed-coefficient tail is the Gram norm of \(\widehat c_L-c\), and hence tends to zero in integrated squared norm. The exact orthogonal projection error proves condition 3.

Finally, assume condition 3. Pairing its residual with either moving column and applying weighted Cauchy-Schwarz gives \(\|C_L-G_L c\|_{L^2}\to0\). Since \(G_L\to I_2\), the actual demodulated means converge strongly to \(c\), which identifies these coefficients by their distributional limit. The weighted norm of the fitted tail equals \(c^*G_L c\), whose integral tends to \(\|c\|_{L^2}^2\). The small residual and Cauchy-Schwarz then give convergence of the total weighted shell mass to that same value. This proves condition 1.

These equivalent criteria use the same nonnegative weights as the dynamic trace reconstruction. Condition 1 tests saturation against the norms of the limiting traces. Condition 2 uses the directly evaluated finite-shell Gram fit and requires time compactness of its measured amplitudes. They give two measurable formulations of the same asymptotic property.

## Weighted shifts and the exact probability flux

We now prove that this property reconstructs the quadratic norm flux for the actual recurrence. The support of \(w_L\) lies in \([L,2L]\), but the flux contains shifts \(k+l\). The small weighted residual still controls every such shifted residual. To show this, set
\[
 Z_k(t)=\sum_j c_j(t)e_{j,k}(t),\qquad R_k(t)=z_k(t)-Z_k(t).
\]
Only large indices are used. For each fixed shift \(l\), the smooth extension of \(w_L\) by zero satisfies
\[
 |w_L(k-l)-w_L(k)|\le C_l L^{-2}.
\]
Consequently
\[
 \int_I\sum_k w_L(k)|R_{k+l}|^2\,dt
 \le \int_I\sum_k w_L(k)|R_k|^2\,dt
      +C_l L^{-2}\int_I\sum_{k\in[L-m,\,2L+m]}|R_k|^2\,dt .
\]
The first term tends to zero by condition 3. The second also tends to zero, using the fact that \(u(t)\) is one fixed bounded Hilbert-space trajectory. Indeed \(z_k=k u_k\), so on the enlarged shell
\[
 L^{-2}\sum |z_k(t)|^2\le C\sum_{k\in[L-m,\,2L+m]}|u_k(t)|^2 .
\]
For each fixed \(t\) the latter tail sum tends to zero by \(u(t)\in\ell^2\). It is bounded by the uniform squared Hilbert norm and measurable by continuity of the individual coordinates. Dominated convergence proves the time-integrated limit. For the fitted tail \(Z_k\), the corresponding unweighted sum multiplied by \(L^{-2}\) is bounded in time integral by
\(C L^{-1}(\|c_o\|_{L^2}^2+\|c_i\|_{L^2}^2)\), since its columns have modulus one and there are \(O(L)\) rows. These estimates apply to \(R=z-Z\) by the squared triangle inequality. We conclude that the weighted squared residual and the finitely many shifted weighted squared residuals all tend to zero in time integral.

The exact smooth partial-mass balance of the actual recurrence is
\[
 \begin{split}
 E_L(t)&=\sum_k\chi_L(k)|u_k(t)|^2,\\
 E_L(t)-E_L(s)&=\int_s^t {\cal F}_L(\tau)\,d\tau,\\
 {\cal F}_L(t)&=2\,\operatorname{Im}\sum_{l>0,k}
     (\chi_L(k)-\chi_L(k+l))
               \overline{u_k(t)}A_l(t,k)u_{k+l}(t).
 \end{split}
\]
Every sum is finite at each \(L\). The identity follows from the finite-coordinate Schrödinger equations and symmetry of the crossing entries. Substituting \(z_k=k u_k\) on the large support, the flux has the simpler expression
\[
 {\cal F}_L(t)=2\,\operatorname{Im}\sum_{l>0,k}
                   l\alpha_l(t)w_L(k)\overline{z_k(t)}z_{k+l}(t)
                    +\mathcal E_L(t),\qquad
 \int_I|\mathcal E_L(t)|\,dt\longrightarrow0 .
\]
To verify the error, on the enlarged shell use
\[
 \chi_L(k)-\chi_L(k+l)=l w_L(k)+O(L^{-2}),\qquad
 \frac{A_l(t,k)}{k(k+l)}=\alpha_l(t)+O(L^{-1}).
\]
The product coefficient thus has error \(O(L^{-2})\), uniformly in time. After summing over the fixed number of shifts, the absolute error is bounded by \(C L^{-2}\sum_{\rm shell}|z_k|^2\), with a bounded enlargement of the shell. Its integral tends to zero by the same dominated-convergence bound for the fixed trajectory. Terms at \(k=0\) are absent for sufficiently large \(L\).

Replacing \(z\) by \(Z\) in the simplified flux gives another error tending to zero in \(L^1(I)\). Indeed write
\(\overline{z_k} z_{k+l}-\overline{Z_k}Z_{k+l}
=\overline{R_k}Z_{k+l}+\overline{Z_k}R_{k+l}+\overline{R_k}R_{k+l}\).
Each mixed term tends to zero by Cauchy-Schwarz in the joint weighted occupation and time measure, since the fitted tails and their shifts have bounded weighted norm and the residuals and shifted residuals have norm tending to zero. The last term has two vanishing factors. Boundedness of the coefficient functions completes the estimate.

For a single fitted ray,
\[
 \overline{e_{j,k}}e_{j,k+l}
       =\rho_j^l(1+l/k)^{i\nu_j}.
\]
The last factor tends uniformly to one on the large shell, and \(\sum_k w_L(k)\to1\). Consequently the diagonal contribution to the simplified flux tends in \(L^1(I)\) to
\[
 2|c_j(t)|^2\operatorname{Im}\sum_{l>0}l\alpha_l(t)\rho_j(t)^l
       =-p_t'(\theta_j(t))|c_j(t)|^2 .
\]
The identity follows from \(\alpha_{-l}=\overline{\alpha_l}\) and the derivative of the real angular function \(p_t\). For the cross terms involving distinct rays \(j\ne\ell\), the shell sum is
\[
 \sum_k w_L(k)
   (\overline{\rho_j}\rho_\ell)^k k^{i(\nu_\ell-\nu_j)}
       \rho_\ell^l(1+l/k)^{i\nu_\ell}.
\]
Its magnitude is \(O(L^{-1})\) uniformly on \(I\). This follows by the same summation by parts as the off-diagonal Gram entry, now including the extra bounded shifted logarithmic factor whose consecutive differences are \(O(L^{-1})\) or smaller on the shell. Multiplying by \(c_j^*c_\ell\) and integrating gives a vanishing contribution by Cauchy-Schwarz in time. Thus the probability flux converges in \(L^1(I)\) along the selected shell sequence to
\[
 {\cal F}(t)=|p_t'(\theta_i(t))||c_i(t)|^2
                      -|p_t'(\theta_o(t))||c_o(t)|^2.
\]

## Reconstructed norm balance and conditional dissipativity

For each fixed endpoint the partial mass tends to the full squared Hilbert norm, \(E_L(t)\to\|u(t)\|^2\). Since the flux convergence is in \(L^1(I)\), it can be inserted into the exact endpoint balance for every pair of times \(s,t\in I\). We obtain
\[
 \begin{split}
 \|u(t)\|^2-\|u(s)\|^2
 &=\int_s^t\left(
      |p_\tau'(\theta_i(\tau))||c_i(\tau)|^2
        -|p_\tau'(\theta_o(\tau))||c_o(\tau)|^2\right)\,d\tau\\
 &=\int_s^t\left(
      \frac{|B_i(\tau)|^2}{|p_\tau'(\theta_i(\tau))|}
        -\frac{|B_o(\tau)|^2}{|p_\tau'(\theta_o(\tau))|}\right)\,d\tau .
 \end{split}
\]
The second equality uses \(B_j=i p_t'(\theta_j)c_j\). In particular the squared norm is absolutely continuous on the interval and its almost-everywhere derivative is the difference of the two normalized trace intensities. This result uses the actual recurrence and the dynamic phase exponents of its moving boundary tests.

For a weak Galerkin trajectory, the preceding hard-wall theorem gives an independent sufficient condition for \(B_i=0\): precompactness of its outgoing finite-wall quantities in local \(L^1\) in time along the chosen Galerkin subsequence. If that condition holds and the present shell saturation criterion holds on the resulting fixed weak trajectory, then for \(s\le t\),
\[
 \|u(t)\|^2-\|u(s)\|^2
   =-\int_s^t \frac{|B_o(\tau)|^2}{|p_\tau'(\theta_o(\tau))|}\,d\tau .
\]
The right side is nonpositive, and is strictly negative when the outgoing distribution has nonzero \(L^2\) mass on that time interval. This is a conditional flux interpretation of a zero incoming dynamic distribution.

The orthogonal projection criterion also specifies what remains to be controlled by a dynamical proof. The linear demodulated means always reconstruct the boundary distributions, but quadratic shell mass can remain in the difference \(D_L\), or in a time-dependent defect of strong convergence of those means. Mass saturation excludes both kinds of residual. Proving either of the two measurable saturation criteria for the actual postcritical weak Galerkin trajectories and proving the needed outgoing compactness remain separate dynamical questions. The reconstruction theorem itself applies to any fixed bounded weak finite-test trajectory satisfying the stated saturation condition, separately in each parity sector.

## Replay

Run `python3 ch39-radiation-shell-flux-reconstruction.py` with NumPy and mpmath, using the pinned preceding frozen-resolvent and dynamic-boundary scripts in their sibling directories. Optional paths select those same source bytes. The finite shell fixture uses actual radiation coefficients at $t=0.3335$, $N_{\rm wave}=1$ and canonical quartic factor $1/2$. The two prescribed ray amplitudes are $0.9+0.1i$ and $0.3-0.2i$. Their limiting flux is approximately $-0.0337692374$. The replay tests the exact Gram projection identity, a residual decaying as $k^{-1/2}$ in the rescaled shell, and a persistent third oscillation which has projection defect approaching $0.09$. At shell radius 200000, the decaying residual has projection defect $3.05\times10^{-7}$ and flux error below $0.00539$ for both parities. These are fixed-time fixtures of the shell estimates. The analytic result above characterizes the norm balance on weak trajectories satisfying the saturation hypotheses.
