# Endpoint-first directional transfer on the charged radiation background

Run `python3 -IB replay.py` here. The single replay uses Python's standard library and GNU/Linux libm for `j0` and `j1`. The verified output is `replay.txt`. All 12 modes use the same background equations and preparation prescription.

## Exact model and experiment

Use expanding LRS Bianchi I with scale factors \((b,a,a)\), volume \(v=ba^2\), fixed \(S=v(H_b-H_a)>0\), coupling \(\kappa>0\), isotropic radiation density \(m_*v^{-4/3}\) with \(A=3\kappa m_*>0\), and a homogeneous massless scalar with conserved charge \(J=v\dot\varphi\ne0\) and density \(J^2/(2v^2)\). Take \(t=0\) at \(v=0\). Hold the preparation volume \(v_*\), transverse radius \(a_*\), coordinate periods and minimally coupled linear test mass \(\mu\) fixed. In the exact #3012 geometry,
\[
 L^2=S^2+3\kappa J^2/2,\quad
 \ell=\tfrac23(1-S/L)=\frac{\kappa J^2}{L(L+S)},\quad
 r=1-\ell/2,\quad x=v/v_*,
\]
\[
 \dot v=y=\sqrt{L^2+A v_*^{2/3}x^{2/3}},\quad
 g=(y+L)/(2L),\quad f=g^{S/L},\quad c=a_*/f(1),\quad
 a=cx^{\ell/2}f,\quad b=v_*x/a^2 .
\]

Use #2995's positive instantaneous state at \(x=1\), with the fixed-volume placement of #3012. The slice proper time is \(t_*(J)=\int_0^{v_*}dv/y=t_*(0)+O(J^2)\). For longitudinal magnitude \(h=|k|\) and transverse magnitude \(K\), take \(\Omega^2=h^2/b^2+K^2/a^2+\mu^2\), \(\Pi=v\dot\chi\), \(\chi_*=(2v_*\Omega_*)^{-1/2}\), and \(\Pi_*=-i v_*\Omega_*\chi_*\). The real spatial mode has mean square one. The experiment sets \(S=\kappa=A=v_*=a_*=\hbar=1,\ \mu=1/5\) and chooses periods \(2\pi\), mode vector \((h,K,0)\in\mathbb Z^3\), and positive \(J=\sqrt{2(L^2-1)/3}\) from rational \(0<\ell\le1/12\).

Set
\[
 P=hc^2/L,\quad Q=Kv_* /(Lc),\quad U=\mu v_*/L,\quad
 x_0=\max(1,Q)^{-1/r},\quad p=P x_0^\ell .
\]
The convention also covers \(Q=0\). Every replay row has \(Q>1\). With \(\sigma=\log(x/x_0)\), \(T=\sigma-3\log g\), \(u=\sqrt L\chi\), the exact equation and data are
\[
 T_\sigma=L/y,\qquad u_{TT}+w^2u=0,\qquad
 w^2=P^2x^{2\ell}f^4+Q^2x^{2r}f^{-2}+U^2x^2,\qquad
 (u,u_T)_*=(1,-iw_*)/\sqrt{2w_*}.
\]
The current is \(i(\bar u u_T-\bar u_Tu)=1\).

First take \(t\downarrow0\) at each fixed finite mode and nonzero \(J\), extracting \(B=\lim t\dot\chi\) from \(\chi=A_{\rm mode}+B\log t+o(1)\). Since \(v\sim Lt\) and \(T=\log t+\mathrm{const}+o(1)\), \(D=\lim u_T=\sqrt L B\). The bare vacuum ratio against homogeneous charge stress for one spatially averaged real mode is \(m=\hbar L^2|B|^2/J^2\). It applies to comoving energy and to the longitudinal affine-null component because the common factor \(b^{-2}\) cancels in the latter and spatial gradients and mass are lower in endpoint order. Define \(m_{\rm ax}=\hbar\kappa/[\pi(L+S)]\) and \(\mathcal M=m/m_{\rm ax}=\pi|D|^2/\ell\).

## Subsequent limits

The joint limits below take nonzero \(J\to0\) and \(h\to\infty\) after extracting each fixed-mode endpoint. Keep the physical parameters, periods, mass and preparation slice as specified above.

| Regime | Additional premise | Endpoint result |
| --- | --- | --- |
| #3012 benchmark | \((1+K^2+\mu^2)/h\to0,\ 0<\ell\le\ell_0<2/3\) | \(\mathcal M=1+O((1+K^2+\mu^2)/h)\), uniformly in charge |
| R116 axis | \(p\to\infty,\ 0<\ell\le\ell_0<2/3\) | \(\mathcal M=1+O((1+\log p)/p+1/h)\), with \(m\to\hbar\kappa/(2\pi S)\) |
| R116 critical, audited in R117 | \(p\to\rho\in(0,\infty)\) | \(\mathcal M=\coth(\pi\rho)+\operatorname{csch}(\pi\rho)\cos(2(p/\ell-\pi/4+\delta_\rho))+o(1)\) |
| R117 deep transverse | \(p\to0,\ P\ge1,\ 0<\ell\le1/12\) | Uniform relative approximation below for all \(\lambda=p/\ell\) |

For #3012 the conformal remainder obeys \(\|\mathcal R\|_{L^1(d\eta)}<4+4K^2+3\mu^2\) in \(S=A=v_*=a_*=1,\ 1<L\le4/3\), with \(d\eta=dt/b\). R116 uses WKB above \(x_0\) with integral bounded by \(C(1+\log p)/(rp)\) for \(p\ge1\), and order-zero Bessel variation below \(x_0\) with integrated coefficient norm bounded by \(C/h+C/p\). The resulting axis estimate covers the replay's sequence \(K=h\), where the #3012 small parameter grows.

At critical scaling, the compact translated limit is \(u''+(\rho^2+e^{2T})u=0\). Future WKB transfer from the instantaneous slice selects, up to a common phase, \(N_\rho H^{(2)}_{i\rho}(e^T)\), \(N_\rho=\sqrt\pi e^{\pi\rho/2}/2\). Its past coefficient \(A_\rho=\sqrt{2\rho}N_\rho 2^{i\rho}/[\sinh(\pi\rho)\Gamma(1-i\rho)]\) has phase \(\delta_\rho\). The second coefficient is \(D_\rho=-q\overline{A_\rho}\), where \(q=e^{-\pi\rho}\). Current conservation gives \(|A_\rho|^2(1-q^2)=1\) and the ratio of reflected to incident current magnitudes is \(q^2\). For a match at \(x=x_0 e^{-M}\), the longitudinal Bessel argument is \(p/\ell-pM+o(1)\) at fixed \(M\). Take the joint limit at fixed \(M\), then \(M\to\infty\). The actual phase \(p/\ell-\pi/4\) survives. Replacing \(p\) by \(\rho\) can interchange the extrema when \((p-\rho)/\ell\to\pi/2\). The limiting phase envelope has extrema \((1-q)/(1+q)\) and \((1+q)/(1-q)\). With \(\rho=\log 2/\pi\) they equal \(1/3\) and \(3\), and the reflected fraction is \(1/4\). Free access to a transverse lattice tower gives the full interval. Select \(p\) within \(\pi\ell/2\) of \(\rho\) for the desired phase modulo \(\pi\), then round the corresponding \(K\) to the nearest point. The change in phase is \(O(1/K)\). The finite replay generates integer modes to 31 significant digits and recomputes the actual phase. [DLMF connection formulas](https://dlmf.nist.gov/10.4) · [DLMF large-argument expansions](https://dlmf.nist.gov/10.17)

For deep transverse scaling set \(c_r=(\gamma-\log(2r))/r,\ d_r=\pi/(2r)\). The uniform result is
\[
 \mathcal M=\frac r\ell\big[(J_0(\lambda)+c_r p J_1(\lambda))^2+
 d_r^2p^2J_1(\lambda)^2\big](1+O(p)).
\]
The longitudinal regular solution \(J_0(\lambda e^{\ell T})\) gives \(a_0=J_0(\lambda), b_0=-pJ_1(\lambda)\) at \(T=0\). The transverse unit-current Hankel wave \(\sqrt\pi H_0^{(2)}(e^{rT}/r)/(2\sqrt r)\) has affine coefficients \(D_r=-i\sqrt{r/\pi}, C_r/D_r=c_r+i d_r\). Their Wronskian gives \(D\) up to phase as \(a_0D_r-b_0C_r+O(p^2/\sqrt{1+\lambda})\). The leading magnitude is bounded below by a constant times \(p/\sqrt{1+\lambda}\) since \(d_r>0\) and \(J_0^2+J_1^2\gtrsim(1+\lambda)^{-1}\). The relative bound thus includes the zeros of \(J_0\). The simpler pure exponential oscillator with \(w=d e^{\beta T}\), \(d,\beta>0\), has exact \(|D|^2=\beta/\pi\) for the future Hankel state, giving pure longitudinal and transverse checks with \(\beta=\ell,r\). [DLMF Wronskians](https://dlmf.nist.gov/10.5) · [DLMF power series](https://dlmf.nist.gov/10.8)

- In the joint limit \(\ell\to0\), if \(\lambda\to\lambda_0<\infty\), then \(\ell\mathcal M\to J_0(\lambda_0)^2\). For \(\lambda_0=0\), \(\mathcal M\sim1/\ell\). At fixed nonzero charge with \(\ell\le1/12\) and fixed \(h\) with \(P\ge1\), \(K\to\infty\) gives \(\mathcal M\to r/\ell\).
- At a positive \(J_0\) zero \(j\), tuning \(\lambda=j+o(\ell)\) gives \(\mathcal M\sim\ell j^2J_1(j)^2[(\gamma-\log2)^2+\pi^2/4]\). For \(\lambda=j+d\sqrt\ell+o(\sqrt\ell)\), \(\mathcal M\to d^2 J_1(j)^2\). Rounding the target \(K\) to the nearest lattice value changes \(\lambda\) by \(O(p/K)\), which gives \(o(\ell)\) detuning at a root. Mere convergence to \(j\) does not fix the limit. These branches and the divergent branch attain every extended nonnegative limit.
- If \(\lambda\to\infty\), \((\pi p/(2r))\mathcal M=\cos^2(\lambda-\pi/4)+O(p+\lambda^{-1})\). The two quadratures give relative control at the minima.
- At \(T=0\), \(\hat t\sim(v_*/L)(p/P)^{1/\ell}\). Along the same root-tuned sequence, the instantaneous comoving ratio divided by \(m_{\rm ax}\) is of order \(1/\ell\) there, whereas its endpoint value is of order \(\ell\). The instantaneous expression is \(\pi(|u_T|^2+w^2|u|^2)/\ell\), with positive limiting numerator by the transverse unit current.

## Explicit bounds for finite cuts

The exact real regular solution \(R\to1,\ R_T\to0\) at \(T\to-\infty\) exists by exponential decay of \(w^2\) at fixed finite mode. Its conserved Wronskian satisfies \(D=W(R,u)=Ru_T-R_Tu\). Evolve \((R,R_T)\) on the finite retained interval and read the absolute Wronskian at its future end.

**Past cut.** The numerical constants in both cutoff bounds below use the replay normalization. For \(Q>1\) the exact coordinate gives \(x=x_0 e^Tg^3\) and
\[
 w^2=g^4(p^2e^{2\ell T}+e^{2rT})+U^2 x_0^2 e^{2T}g^6 .
\]
Here \(g-1\le x^{2/3}/4\) and \(g\le5/4\). Consequently \(0\le w^2-p^2e^{2\ell T}\le\sum_i b_i e^{\alpha_i T}\) with pairs \((b_i,\alpha_i)\) equal to \((4p^2 x_0^{2/3},2\ell+2/3)\), \((3,2r)\), and \((4U^2x_0^2,2)\). The longitudinal Green function obeys \(|G(T,s)|\le T-s\) by backward energy on its \(s\) variable, and \(|\partial_TG(T,s)|\le1+\tfrac12p^2e^{2\ell T}(T-s)^2\) by integrating the equation in \(T\). By the regular-solution Volterra equation and \(|J_0|\le1\), the absolute Bessel seed errors at \(T_a\) satisfy
\[
  E_R=\frac{I}{1-I},\quad E_V=\frac{\sum_i b_i e^{\alpha_i T_a}
  (1/\alpha_i+p^2e^{2\ell T_a}/\alpha_i^3)}{1-I},
  \qquad I=\sum_i b_i e^{\alpha_i T_a}/\alpha_i^2<1 .
\]
Monotonic \(w\) bounds forward growth in the real-state norm \(\sqrt{wR^2+R_T^2/w}\) by \(\sqrt{w_b/w_a}\). The Wronskian error is at most this amplification times \(\sqrt{w_aE_R^2+E_V^2/w_a}(1+\xi/w_b)/\sqrt{2}\), with \(\xi=0\) at the physical slice and \(\xi=(\log w)_T/2\) at a WKB cut.

**Future cut.** Use the actual slice data whenever the integration reaches \(T_*\). For a cut \(T_b<T_*\), write \(q_w=(\log w)_T\). Each unsquared frequency summand has logarithmic derivative in \([0,3/2]\) and second logarithmic derivative in \([0,5/12]\), using \((\log g)_T=2(g-1)/3\). Thus \(q_w'\le5/12+9/8\) by the variance bound and the WKB residual over the amplitude, \(|-q_w'/2+q_w^2/4|\), is bounded by \(4/3\). The conjugate unit-current WKB basis has an induced 1-norm transfer rate at most \(4/(3w)\). Slice coefficients differ from the positive trial wave by at most \(3/(4w_*)\) up to phase. Since \(w\ge e^{rT}\), the coefficient error at \(T_b\) is at most
\[
 F_b=(1+\tfrac34e^{-rT_b})\exp(4e^{-rT_b}/(3r))-1 .
\]
For real \(R\) its absolute Wronskians with the two WKB basis states agree. Hence \(F_b\) also bounds the relative Wronskian magnitude error from the omitted future. Combine the additive past and relative future amplitude errors, then square and multiply by \(\pi/\ell\).

The printed cutoff ranges account for the omitted past and future using bounds derived for exact finite-interval integration. Their evaluation uses binary64 RK4 and libm. The coarse/fine comparison changes the cuts and step together and serves as a sensitivity check. The printed ranges exclude discretization and rounding error and are not certified numerical intervals. The result concerns a bare one-real-mode ratio on the prescribed background. Charge-zero evolution, a uniform simultaneous proper-time endpoint, continuum renormalized stress and backreaction are outside its scope. A squeezed current-one state can select a different critical result, since the incoming positive instantaneous prescription fixes more than the current.

## Source records

The exact geometry and the fixed-volume small-charge normalization are pinned to the accepted [longitudinal transfer](https://github.com/the-omega-institute/trureturing-experiments/blob/c7772cc6f3b53bbe4b9ec54f07187c4508986b90/experiments/quantum-geometry/radiation-charged-small-charge-longitudinal/README.md). The [fixed-charge directional analysis](https://github.com/the-omega-institute/trureturing-experiments/blob/2ebc2e73c9d0edc556ec13f2d62c8aac054982ab/experiments/quantum-geometry/radiation-charged-directional-ultraviolet/README.md) gives the common physical prescription and its fixed-charge scaling.
