# The marked scalar radiation cubic near a planar triad

In the fixed marked ADM volume chart, a scalar triad with fixed transverse daughter momentum retains the degree \(7/2\) of the normalized planar cubic coefficient. The leading coefficient changes by a term quadratic in the transverse momentum. This term comes from the second-order trace response and the geometric part of the spatial momentum constraint. [Research issue #2193](https://github.com/the-omega-institute/trureturing-experiments/issues/2193) · [Planar cubic and its linear curvature coordinates](https://github.com/the-omega-institute/trureturing-experiments/pull/2185)

## Logarithmic shape and the trace row

Take the marked radiation barotrope \(\rho(n)=C_{\rm mat}n^{4/3}\) with fixed material density and pure ADM gravity. Use the homogeneous log-volume clock \(Q=2\log(a/a_*)\) on the expanding flat three-torus. Set \(V=a^3,\ h={\cal H}/a,\ A=M^2a/2,\ d=A/h,\ Z=3M^2Vh,\ s=4M^2Vh^2\). Work on a compact interval at positive volume. The metric shape is \(\gamma=a^2e^S\), with \(S\) symmetric and traceless. Let \(P\) be the exact conjugate symmetric traceless momentum to \(S\) on the fixed-volume chart. Write \(\pi\gamma\) for mixed metric momentum and \(T=\operatorname{tr}(\pi\gamma)\).

The differential of the matrix exponential gives the symmetric-frame expression
\[
 e^{-S/2}\delta(e^S)e^{-S/2}=\int_{-1/2}^{1/2} e^{zS}\delta S\,e^{-zS}\,dz.
\]
The linear term in \(S\) in this integral cancels. Thus the symmetric-frame trace-free momentum is \(P+O(\varepsilon^3)\) when \(S,P\) scale by \(\varepsilon\). Returning to mixed indices,
\[
 \pi\gamma=T I/3+P+\tfrac12[P,S]+O(\varepsilon^3).
\]
The kinetic term through cubic order is \(2(\operatorname{tr}P^2-T^2/6)/(M^2V)\). In the symmetric frame the correction starts at order four in this trace square. The coordinate density \(\sqrt{\det\gamma}\) is constant on each slice, so \(\Gamma^k_{ik}=0\). The other momentum row \(C_i=-2\partial_j(\pi\gamma)^j{}_i+2\Gamma^k_{ji}(\pi\gamma)^j{}_k\) then has coefficients
\[
 C_{1,i}=-2\partial_jP^j{}_i-\tfrac23\partial_i T_1,\qquad
 C_{2,i}=-\partial_j[P,S]^j{}_i-\tfrac23\partial_iT_2+2\Gamma^k_{ji,1}P^j{}_k .
\]
Expand \(T=-Z+\varepsilon T_1+\varepsilon^2T_2+\varepsilon^3T_3+\cdots\), and let \(R_j\) be the corresponding Ricci scalar coefficients. The pressure energy has expansion \(m_0+(\gamma^{ij}C_i C_j)/(2s)+O((\gamma^{ij}C_i C_j)^2)\). The scalar row and the conformal clock give
\[
 \begin{split}
 T_1&=\frac{M^2V}{4h}R_1,\\
 T_2&=-\frac1{2h}\left[
     \frac{2\operatorname{tr}P^2-T_1^2/3}{M^2V}
     -\frac{M^2V}{2}R_2+\frac{|C_1|^2}{2sa^2}\right],\\
 2hT_3+B_3&=0,\quad
 B_3=-\frac{2T_1T_2}{3M^2V}-\frac{M^2V}{2}R_3
          +\frac{C_1\cdot C_2-C_1^T S C_1/2}{sa^2},\qquad
 H_{\eta,3}=a\int B_3\,d^3x.
 \end{split}
\]
The determinant condition reduces the Ricci contraction to \(\gamma^{ij}(\partial_k\Gamma^k_{ij}-\Gamma^k_{j\ell}\Gamma^\ell_{ik})\). Its terms through \(R_3\) follow by multiplying the Taylor coefficients of \(e^S\), \(e^{-S}\) and their derivatives in the Christoffel formula. In the planar scalar sector \(S=u\,\operatorname{diag}(2,-1,-1)\) and \(P=(p/6)\operatorname{diag}(2,-1,-1)\). Here \(2\Gamma^k_{jx,1}P^j{}_k=p u_x\), the commutator vanishes, and \(R=a^{-2}e^{-2u}(2u_{xx}-7u_x^2/2)\). These give the planar row. [Material gauge and reduced constraints](https://github.com/the-omega-institute/trureturing-experiments/pull/2003) · [Volume Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2143)

## Scalar polarization and two angular terms

For a nonzero Fourier leg \(k_j\), put \(r_j=|k_j|\) and \(n_j=k_j/r_j\). Insert the linear scalar polarizations \(S_j=u_j(3n_jn_j^T-I)\) and \(P_j=(p_j/6)(3n_jn_j^T-I)\). Then \(T_{1,j}=-d r_j^2u_j\), and with \(W=p+T_1\) one has \(C_1=-2\nabla W/3\). For the radiation scalar curvature coordinate \(\xi=L\chi\), \(L=(3M c a{\cal H})^{-1}\), the fixed linear change of variables gives \(u=\xi'-2{\cal H}\xi\), \(W+Zu=-Z{\cal H}\xi\), with \(c=1/\sqrt3\). Evaluate the cubic on these linear scalar data. This is a projection of the cubic to three scalar slots, with the metric terms in the constraints included. [Canonical scalar curvature map](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

For incoming \(k=N e_1\), let the daughters be \(p=(m,\ell)\) and \(q=(N-m,-\ell)\), where \(\ell\in\mathbb Z^2\) is fixed and \(\varepsilon\le m/N\le1-\varepsilon\). The signed Fourier vectors of the coefficient are \(k_1=-k,k_2=p,k_3=q\), with time multipliers \(\lambda_j=-ic\epsilon_j r_j\), \(\epsilon=(-1,1,1)\), and unit amplitudes for \(\xi\) prior to Fourier normalization. Thus \(u_j=\lambda_j-2{\cal H}\). Write \(\mathscr C=|k_2\times k_3|^2=N^2|\ell|^2\), which is also the squared area of either other pair by \(k_1+k_2+k_3=0\). The ordered coefficient is half the full polarization over the six assignments of the labels.

Two identities reduce the possible high powers in the angular correction. In \(C_1\cdot C_2\), the derivative of \([P_b,S_c]\) carries the vector \(k_b+k_c=-k_a\). The matrix is skew and \(C_{1,a}\) is longitudinal, so the contraction is zero. Symmetry of \(P_b\) cancels the first and third derivatives in the linear Christoffel formula. The connection contraction is therefore \(i(k_c)_i\operatorname{tr}(P_bS_c)\), with
\[
 \operatorname{tr}(P_bS_c)=p_bu_c(1-\tfrac32\sin^2\theta_{bc}).
\]
Also the terms linear in \(T_2\) in the integrated \(B_3\) combine to \(-4\int\Delta(W+Zu)T_2/(9sa^2)\) by periodic integration by parts. The identity \(W+Zu=-Z{\cal H}\xi\) reduces its nominal order.

In the connection term retain \(p_b=d r_b^2u_b\) and \(W_a=-Zu_a\) for degree seven. The relevant ordered sum is
\[
 \tfrac12\sum_{\rm perm}r_b^2(k_a\cdot k_c)(1-\tfrac32\sin^2\theta_{bc})
 =-2\mathscr C+\tfrac94\mathscr C=\tfrac14\mathscr C .
\]
In the first term use \(k_a\cdot k_c=(r_b^2-r_a^2-r_c^2)/2\) and the squared-area identity. In the second use \(r_b^2\sin^2\theta_{bc}=\mathscr C/r_c^2\) and \(\sum_{a\ne c} k_a\cdot k_c=-r_c^2\). Thus the connection gives \(-Zd\,\mathscr C\,u_1u_2u_3/(6sa^2)\) inside the integral of \(B_3\). The contribution vanishes on axis, so this is an angular term.

The leading quadratic kinetic expression in \(T_2\) has a separate angular factor. For a pair \(b,c\) its numerator is
\[
 2\operatorname{tr}(P_bP_c)-T_{1,b}T_{1,c}/3
  =-\tfrac12 d^2\mathscr C u_bu_c
\]
when both \(p_j\) are replaced by their highest-degree \(d r_j^2u_j\). It gives \(d^2\mathscr C u_bu_c/(4hM^2V)\) in \(T_2\) and hence
\[
 -\frac{Z{\cal H}d^2\mathscr C}{9sa^2hM^2V}
        \sum_a r_a^2 u_bu_c
\]
in the ordered trace feedback, with \(b,c\) the complementary labels. At fixed \(\ell\), \(\sum_a\lambda_a=O_{\varepsilon,\ell}(N^{-1})\). As \(r_a^2=-\lambda_a^2/c^2\), the degree-four term \(\sum r_a^2\lambda_b\lambda_c\) is \(-(\prod\lambda_j)\sum\lambda_j/c^2=O(N^2)\). After multiplication by \(\mathscr C\), it gives no degree-six term. The next term is
\[
 -2{\cal H}\sum_a r_a^2(\lambda_b+\lambda_c)
       =-18{\cal H}\prod_j\lambda_j+O_{\varepsilon,\ell}(N).
\]
This uses \(\sum\lambda_j^3=3\prod\lambda_j+O(N)\), which follows by factoring the difference by \(\sum\lambda_j\). The trace feedback thus gives \(Zd\,\mathscr C\,\prod\lambda_j/(sa^2)\) with error \(O(N^4)\).

All remaining terms have total momentum degree at most six after the displayed integrations by parts. Their difference from the axial versions is \(O_{\varepsilon,\ell}(N^4)\). After rescaling the vectors by \(N\), the lengths stay bounded away from zero and all coefficients are smooth in \(\ell/N\). A rotation by \(\pi\) in the transverse plane reverses \(\ell\) and leaves every contracted scalar unchanged, so the difference begins at order \(|\ell/N|^2\). This also covers the lower-degree factors in the displayed connection and trace terms.

## The leading ordered coefficient

Use the planar bracket convention in which the oscillator prefactor is \(aA L^3/(2c^2\sqrt{2{\cal V}}\sqrt{\omega_k\omega_p\omega_q})\). In this bracket the sum of the two angular pieces above is
\[
 \frac{5}{24{\cal H}^2}\,\mathscr C\prod_j\lambda_j+O_{\varepsilon,\ell}(N^4).
\]
Here \(c^2Zd/(Asa^2)=1/(4{\cal H}^2)\), and the connection and trace terms give the factor \(5/6\). At fixed \(\ell\), \(\prod_j\lambda_j=-ic^3N m(N-m)+O_{\varepsilon,\ell}(N)\). Write \(x=m/N\). Adding the axial leading coefficient yields the ordered bracket
\[
 -ic^3 N^3 m(N-m)
   \left[\tfrac32(1-x(1-x))+\frac{5|\ell|^2}{24{\cal H}^2}\right]
     +O_{\varepsilon,\ell}(N^4).
\]
The leading normalized matrix entry therefore grows with degree \(7/2\). Uniformity here holds for fixed transverse momentum, positive compact time intervals, and \(x\) bounded away from the endpoints. The transversely summed operator graph needs a joint estimate as \(|\ell|\) increases with \(N\). Mixed tensor or vector slots and closure of the full nonlinear dynamics remain open.

## Replay

    python3 -B ch39-marked-radiation-nonplanar-symbol.py

The replay uses NumPy and mpmath at 65 decimal digits. It checks the raw constraint residual, the two pressure contractions, and six planar controls including equal daughters. Rotations of the lattice axes, daughter exchange, and conjugation preserve the expected coefficient. At \(N=2048\) the three transverse ratios differ from their leading predictions by at most \(8.4\times10^{-4}\) relative.
