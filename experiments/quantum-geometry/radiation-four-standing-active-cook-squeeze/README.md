# The logarithmic energy step in the four-standing Cook coordinates

At the longitudinal width of the four-standing polynomial Cook packets, the completed exact coherent-state energy has a sharp limiting spectral threshold. The window is exponential in the large ray amplitude and in its longitudinal spread. Below the threshold, the short-time exact evolution tends strongly to the initial state. The full evolution converges to the lower-region projection in the weak operator topology in measure of duration. Its time averages converge strongly to the same projection times the integral of the time weight.

## The affine chart and the energy scale

Use the fixed raw canonical phase coordinates of the exact-symbol crossing and its positive anti-Wick Hamiltonian \(A_{t,R}\). Its symbol is
\[
 F_{t,R}(z)=1+\chi(|z|/R)(F_t(z)-1),\qquad F_{t,\infty}=F_t .
\]
Here \(\chi\) has values in \([0,1]\), is one up to radius argument one, and is zero from argument two on. The completed symbol \(F_t\) agrees with the exact energy in a fixed high-radius cone about one positive-cubic critical ray \(r_*\). It has a uniform global exponential upper bound and a relative Lipschitz time bound on a compact time interval \(I\) across \(c\). In the cone,
\[
 F_t(z)e^{-\ell(z)}\longrightarrow c_{\mathrm{ex}}(t)>0
\]
uniformly on smaller closed cones and in \(t\). The real raw shape functional \(\ell\) is fixed, with \(\nu=\ell(r_*)>0\). The agreement cone, completion and coherent-state covariance are those in the exponential tangent. [Exact-symbol crossing](https://github.com/the-omega-institute/trureturing-experiments/pull/2769) · [Exponential tangent](https://github.com/the-omega-institute/trureturing-experiments/pull/2774)

Fix the constant linear symplectic map \(S\) from the polynomial ray chart \((x,\eta,U)\) to raw coordinates, with \(S e_x=r_*\). Let \(h\downarrow0\) denote the distance to the critical reading in the polynomial well chart and put
\[
 a=K/h,\qquad l=h^{-1/4},\qquad
 d_h=a r_*+S(0,b_h,u_h),\qquad
 S_h=S\,\operatorname{diag}(l,l^{-1},1,\ldots,1).
\]
The polynomial chart has \(K=3C/(4\kappa)>0\), where \(C\) is the critical cubic coefficient and \(\kappa\) is the opening derivative. The momentum and transverse center offsets \(b_h,u_h\) can be any uniformly bounded families. The actual Cook chart has \(b_h=b\) from equation (2) of its construction and \(u_h=0\). A fixed affine transverse recentering is also allowed. The coordinates are ordered with the longitudinal pair first. Let \(J_h\) denote the metaplectic operator for \(S_h\) followed by Weyl translation by \(d_h\). Its covariance is \(J_h^*l_0^w J_h=(l_0(d_h+S_h\cdot))^w\) for any real linear \(l_0\). The variable \(X\) denotes the longitudinal position in the fixed Hilbert space of \(J_h\). The chart is held fixed over each time interval under study. [Polynomial Cook chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2680)

One may take \(R_h=\infty\) throughout. More generally assume a radial cutoff with \(\liminf_{h\downarrow0}\chi(a|r_*|/R_h)>0\). This bounds \(a/R_h\) and supplies a fixed positive margin for the mask at \(a|r_*|/R_h\). For \(|w|\le\eta a\) the change in the cutoff argument is \(O(\eta)+O(a^{-1})\). Uniform continuity of \(\chi\) gives a positive lower bound throughout this ball for a fixed sufficiently small \(\eta>0\). The ball also stays in a smaller closed agreement cone.

Fix a real threshold parameter \(s\). Define
\[
 \epsilon_h=\exp[-\ell(d_h)-l s],\qquad
 H_h(t)=\epsilon_h J_h^* A_{t,R_h} J_h,\qquad
 P_s=\mathbf 1_{\{\nu X<s\}}.
\]
The scale retains the exact scalar offset \(\ell(d_h)\). Replacing it by \(a\nu\) changes the scale by a bounded positive factor and gives the same threshold projection. For every fixed \(E>0\),
\[
 \mathbf 1_{[0,E]}(H_h(t))\ \longrightarrow\ P_s,\qquad
              (1+H_h(t))^{-1}\ \longrightarrow\ P_s                 \tag{1}
\]
strongly and uniformly for \(t\in I\). Thus one has the same spectral step at every fixed positive multiple of \(\exp(\ell(d_h)+ls)\). The inverse in (1) is a bounded resolvent readout of the zero and diverging energy sectors.

## Coherent tests for the two spatial half-spaces

Write \(w=z-d_h\) and \(G_{h,t}(w)=e^{-\ell(d_h)}F_{t,R_h}(d_h+w)\). For \(|w|\le\eta a\), the cone asymptotic and cutoff hypothesis give \(G_{h,t}(w)\ge d e^{\ell(w)}\) and \(G_{h,t}(w)\le D e^{\ell(w)}+e^{-\ell(d_h)}\). On the whole phase space \(G_{h,t}(w)\le D' e^{B'|w|}\), by the global exponential bound and \(a\le |w|/\eta\) outside the small relative ball. The fixed boost and transverse offsets are absorbed in the constants. The form of \(H_h(t)\) on a chart vector \(v\) is therefore the coherent expectation of \(e^{-ls}G_{h,t}\) on \(M_hv\), where \(M_h\) is the metaplectic part of \(J_h\).

For the lower half-space start with a tensor product \(v(X,X_\perp)=v_1(X)v_\perp(X_\perp)\), where \(v_1\) is smooth with compact support in \(\{\nu X<s\}\) and \(v_\perp\) is a fixed finite Hermite vector. Suppose \(\nu X_0\le s-\delta\) on that support for \(\delta>0\). Regularize \(v_1\) by convolution with the unit-integral Gaussian of width \(d=l^{-3/4}\), obtaining a vector \(v_h\to v\) in Hilbert norm. This convolution is a Bochner integral of normalized Gaussians at centers \(X_0\) in the original compact support with \(L^1\) coefficient at most \(C_v d^{-1/2}\). For example the unit-integral Gaussian \((\sqrt\pi d)^{-1}e^{-X^2/d^2}\) is a constant of size \(d^{-1/2}\) times the normalized Gaussian \((\sqrt{\pi/2}\,d)^{-1/2}e^{-X^2/d^2}\).

After \(M_h\), each such packet has phase center \(lX_0 r_*\). Its maximal Gaussian width is bounded by a constant times \(1+ld\), since its longitudinal position width is \(ld\), its momentum width is proportional to \((ld)^{-1}\), and the remaining Hermites and chart \(S\) are fixed. Its coherent coefficient squared at offset \(w\) is bounded by \(C e^{-c|w-lX_0r_*|^2/(1+l^2d^2)}\), uniformly in \(h,X_0\). To see the bound, write its Wigner distribution as the symplectic image of a fixed Gaussian times a polynomial, with the extra longitudinal scaling and displacement. The absolute value is dominated by a Gaussian after absorbing the fixed polynomial. Convolution with the fixed vacuum Wigner Gaussian gives the coherent density bound by completing a square or extracting half the Gaussian exponent and integrating over the fixed Wigner variables. The exponential moment with the original coherent measure is at most
\[
          C(1+ld)^8 \exp\big(l\nu X_0+C(1+l^2d^2)\big).
\]
Indeed translate \(w\) by its center, then complete the square with the linear functional \(\ell\). The exact Gaussian coefficient is unnecessary for this bound. The estimate uses \(l^2d^2=l^{1/2}=o(l)\). On \(|w|>\eta a\), the global bound \(e^{-ls}G_{h,t}\le C e^{|s|l+B'|w|}\) costs at most an exponential linear in \(|w|\) and \(l\). The same Gaussian dominates it there since \(a\asymp l^4\), \(|lX_0r_*|=O(l)\), and the square width is \(O(l^{1/2})\). The integral there decays faster than \(e^{-c'l}\). On the inner ball the preceding moment bound, the gap \(\delta l\) and the constant term \(\exp[-\ell(d_h)-ls]\) give a uniform exponentially small normalized form expectation. Apply the triangle inequality in the weighted coherent \(L^2\) space to the Bochner integral. The polynomial coefficient cost \(O(d^{-1/2})\) does not affect the limit. Consequently
\[
                    \sup_{t\in I} q_{H_h(t)}[v_h]\longrightarrow0.     \tag{2}
\]
In particular the norm of the part of \(v_h\) outside \(\mathbf 1_{[0,E]}(H_h(t))\) tends to zero, by spectral Markov. Approximation by \(v_h\) and density of these tensor products prove that the spectral projection converges to the identity on \(\operatorname{ran}P_s\).

For the upper half-space it suffices to test a smooth compact longitudinal profile with support in \(\{\nu X\ge s+2\delta\}\), times fixed transverse Hermite vectors. Its translated coherent probability tends to zero outside \(|w|\le\eta a\) by the quadratic moment bound \(C_v(1+l^2)\). This follows by integrating the coherent quadratic symbol and using covariance of the corresponding physical position and momentum operators under \(M_h\). Its distribution of \(\ell(w)/l\) tends weakly to that of the position observable \(\nu X\) on \(v\). For detail the characteristic function is the expectation of
\[
 e^{-\xi^2\|\ell\|^2/(4l^2)}e^{i\xi (S_h^{\mathsf T}\ell/l)^w}
\]
on \(v\), by the Gaussian coherent convolution for a linear symbol. The coefficient \(S_h^{\mathsf T}\ell/l\) tends to \(\nu e_X\). The Weyl translations are strongly continuous in their coefficients, so the characteristic functions converge to those for \(\nu X\). Alternatively use Fourier inversion against smooth scalar tests and the preceding quadratic moment bound to pass to all bounded continuous tests. Thus almost all the coherent norm of \(M_hv\) lies in the region
\[
                  \Omega_h=\{|w|\le\eta a,\ \ell(w)\ge l(s+\delta)\}.
\]
The region is independent of \(t\). For any unit \(u\in\operatorname{ran}\mathbf 1_{[0,E]}(H_h(t))\), its coherent probability on \(\Omega_h\) is at most \(C E e^{-l\delta}\), by the lower form bound there. The coherent isometry expresses \(\langle v,u\rangle\) as the phase-space pairing of the two coherent coefficients of \(M_hv,M_hu\). Split this pairing over \(\Omega_h\) and its complement. Cauchy–Schwarz shows that its supremum over such \(u\) tends to zero uniformly in \(t\). Thus the spectral projection converges to zero on the upper half-space. The boundary \(X=s/\nu\) has Lebesgue measure zero, so the two density arguments prove the spectral assertion of (1).

More generally, for continuous \(g\) on \([0,\infty]\), the spectral theorem gives \(g(H_h(t))\to g(0)P_s+g(\infty)(1-P_s)\) strongly and uniformly in \(t\). On the lower half-space the spectrum concentrates below each fixed \(E>0\), and on the upper one its spectrum escapes every such fixed interval. First use a sufficiently small or large fixed \(E\) for the corresponding vector and then apply the projection limit. The resolvent assertion follows with \(g(E)=(1+E)^{-1}\).

## Short-time propagation and time averages

Let the reference reading \(t_h\) be any sequence in a fixed compact subset of the interior of \(I\), for example \(c-h\) in the common reading. Write
\[
        V_h(\tau)=J_h^*U_{R_h}(t_h+\epsilon_h\tau,t_h)J_h .
\]
The relative time Lipschitz constant in the \(\tau\) clock is \(O(\epsilon_h)\). On a fixed finite chart Hermite vector \(\phi\), the Gaussian Wigner comparison above with full longitudinal width \(l\) gives
\[
    \sup_{t\in I}q_{H_h(t)}[\phi]\le
                      C_\phi(1+l)^8\exp(C_\phi l^2+|s|l).
\]
Multiply by \(\epsilon_h\). The result tends to zero since \(\ell(d_h)=a\nu+O(1)\) and \(l^2=o(a)\). The fixed-time form comparison for the exact-symbol unitary evolution therefore gives
\[
    \sup_{|\tau|\le T}\|(V_h(\tau)-e^{-i\tau H_h(t_h)})\phi\|\to0
                                                        \quad(T<\infty).
\]
Indeed comparison to one frozen step bounds the square by \(C_T\epsilon_h q_{H_h(t_h)}[\phi]\), also for negative \(\tau\) by the backward construction. Density and unitarity extend this comparison to every fixed chart input. The time bound for an unbounded squeezed form budget follows here from the exponentially shorter physical time. [Frozen-step energy estimate](https://github.com/the-omega-institute/trureturing-experiments/pull/2769)

For \(v=P_s v\), split the frozen spectral calculus at fixed \(E>0\). The low part of \((e^{-i\tau H_h}-1)v\) has norm at most \(T E\|v\|\) and the high part tends to zero for that \(E\) by (1). Then let \(E\) decrease to zero. This proves \(V_h(\tau)v\to v\) strongly, uniformly on bounded \(\tau\)-intervals. For every \(b\in L^1(\mathbb R)\) of compact support,
\[
             \int b(\tau)V_h(\tau)\,d\tau
                  \ \longrightarrow\ \left(\int b(\tau)\,d\tau\right)P_s
                  \qquad\text{strongly}.                           \tag{3}
\]
Use the uniform frozen comparison and the spectral theorem, which gives \(\widehat b(H_h(t_h))\) for the frozen integral, with \(\widehat b(E)=\int b(\tau)e^{-i\tau E}\,d\tau\). This continuous multiplier has \(\widehat b(\infty)=0\) by the Riemann–Lebesgue lemma, so the foregoing two-sector calculus proves (3).

## Weak operator convergence in duration

For every \(T<\infty\) and fixed chart vectors \(v,w\),
\[
 \int_{-T}^{T}\left|\langle w,(V_h(\tau)-P_s)v\rangle\right|^2\,d\tau
                              \longrightarrow0.                      \tag{4}
\]
To show this, fix the reference readings \(t_h\) and write \(H_h=H_h(t_h)\). Its kernel is zero because its symbol is strictly positive and the coherent transform is isometric. For a vector \(v\), let \(\mu_{h,v}(B)=\langle v,\mathbf 1_B(H_h)v\rangle\) denote its scalar spectral measure. The measure induced by \(E\mapsto l^{-1}\log E\) converges weakly to the spectral measure of \(\nu X-s\) on \(v\). Indeed the threshold at a logarithmic height \(r\) is exactly the projection at energy \(1\) for the same chart with \(s\) replaced by \(s+r\). Equation (1) gives convergence of all these cumulative masses to \(\|\mathbf 1_{\{\nu X-s<r\}}v\|^2\). The limit is absolutely continuous since \(X\) is multiplication by a real coordinate and \(\nu>0\).

Assume first that \(v\) has longitudinal support on \(\nu X\ge s+2\delta\) for some \(\delta>0\). The logarithmic law gives \(\mu_{h,v}([0,e^{l\delta}])\to0\). Above \(e^{l\delta}\), any energy interval of length at most \(2R\) maps to a log interval of length at most \(2R e^{-l\delta}/l\). For any sequence of interval widths \(\gamma_h\to0\), the maximum mass of a log interval of that width tends to zero. To see this, the log cumulative functions converge uniformly by monotonicity and continuity of the limiting cumulative function. One can first make both tails small and then use a finite partition into fixed intervals of small limit mass to sandwich the cumulative functions. If \(D_h\) is the uniform cumulative error and \(\omega\) a modulus for the limiting cumulative function, the mass of any log interval of width at most \(\gamma_h\) is bounded by \(2D_h+\omega(\gamma_h)\). Closed endpoints follow by taking one-sided limits. Consequently for each fixed \(R>0\),
\[
 m_h(R):=\sup_{E\ge0}\mu_{h,v}([E-R,E+R])
 \ \le\ \mu_{h,v}([0,e^{l\delta}])
      + 2D_h + \omega(2R e^{-l\delta}/l)\ \longrightarrow0.           \tag{5}
\]
Spectral measures in this formula are extended by zero on negative energies. The bound compares windows at arbitrary energy centers, including intervals meeting the low-energy edge.

Let \(\rho_h(B)=\langle w,\mathbf 1_B(H_h)v\rangle\), a finite complex measure. For any Borel \(B\), partition \(B\) and use orthogonal spectral projections and Cauchy–Schwarz to obtain \(|\rho_h|(B)\le\sqrt{\mu_{h,w}(B)\mu_{h,v}(B)}\). In particular \(|\rho_h|(\mathbb R)\le\|w\|\|v\|\), and its maximum mass in an interval of radius \(R\) is at most \(\|w\|\sqrt{m_h(R)}\). The squared \(L^2[-T,T]\) norm of the frozen matrix element is the double spectral integral against \(\rho_h\otimes\overline{\rho_h}\) with kernel
\[
 K_T(E-E')=\int_{-T}^T e^{-i\tau(E-E')}\,d\tau,\qquad
 |K_T(d)|\le\min(2T,2/|d|).
\]
The restriction to \(|E-E'|\le R\) is bounded in modulus by \(2T\|w\|^2\|v\|\sqrt{m_h(R)}\). The complementary region contributes at most \(2\|w\|^2\|v\|^2/R\). Let \(h\) tend to zero and then \(R\) to infinity. This proves (4) in the frozen comparison for these upper-side inputs. Approximation extends it to every \(v=(1-P_s)v\). On the lower-side inputs, uniform strong convergence already holds. The uniform short-time comparison to the frozen group proves (4) for \(V_h\).

Both \(V_h(\tau)\) and \(P_s\) lie in the operator unit ball. A countable dense set of vector pairs metrizes its weak operator topology. Equation (4) and the bound on the unit ball give convergence in measure of that metric by testing finitely many pairs and bounding the remaining weighted tail. In particular, from any sequence \(h\to0\) one can extract a subsequence with almost-everywhere weak operator convergence on each compact duration interval.

For a vector with \((1-P_s)v\ne0\), there can be no strong propagator limit throughout any fixed duration interval of positive length. If a strong limit existed there, even along a subsequence almost everywhere in \(\tau\), integration against all compactly supported time tests in that interval would identify its value as \(P_s v\) almost everywhere. Unitarity would keep its norm at \(\|v\|\), a contradiction. The question of weak cancellation at individual nonzero durations remains open for this exact family. For example, a growing sequence of integer energies always has the same phase at duration \(2\pi\), so the spectral step alone cannot give pointwise cancellation.

The spectral and propagation limits also apply to chart inputs \(v_h\to v\) in norm. The readouts are uniformly bounded, so the change of input costs \(O(\|v_h-v\|)\). In particular one can start the exact-symbol evolution at a strict reference reading with the polynomial Cook profile of equation (5) in the fixed chart at that reading. After removing its scalar phase, the chart inputs converge to the leading product of longitudinal and transverse oscillator eigenstates. The projection \(P_s\) reads the part of that longitudinal profile with \(\nu X<s\). [Polynomial Cook profiles](https://github.com/the-omega-institute/trureturing-experiments/pull/2680)

## Replay

The standard-library companion checks the source pins, affine shifts, the covariance and Gaussian energy estimates, scalar time averages, and the spectral-window bound on a family with an atomless logarithmic limit. It uses exact rational arithmetic for the scaling comparisons and compares sample Gaussian moments with quadrature.

Run in the published experiment directory. The flags accept explicit input files when using scratch copies.

```sh
python3 ch39-radiation-four-standing-active-cook-squeeze.py \
  --cook ../radiation-four-standing-incoming-loss/README.md \
  --tangent ../radiation-four-standing-exponential-tangent/README.md \
  --crossing ../radiation-four-standing-coherent-crossing/README.md
```
