# Negative low-longitudinal potential accumulation

## Fixture and exact charge pair

Take \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), and transverse ray momentum \((1,0)\). Use all sufficiently large real \(R\), \(\ell=p/R\), \(p\in[1,2]\), \(\nu=1-3\ell/2\), \(L=1/\nu\), \(r=1-\ell/2\), \(y(x)=\sqrt{L^2+3x^{2/3}}\), \(f(x)=((y(x)+L)/(2L))^\nu\), \(c=1/f(1)\), and \(\lambda=c^2/L\). Use the positive charge \(J(p)=\sqrt{4(L^2-1)/3}\). Each charge has \(x_c=(\ell/(R\lambda))^{1/\ell}\) and longitudinal ray momentum \(\beta(x_c)\), where \(\beta(x)=x^\nu/(c^3 f(x)^3)\). At fixed common \(\zeta\in[1,2]\), determine \(x_R=x_c v_R\) by
\[
 \int_0^{v_R} D(v)\,dv=\zeta\int_0^1 D(v)\,dv,\qquad
 D(v)=\frac{v^{1-\ell}(L/y(x_cv)) f(x_cv)^{-2}}
 {\sqrt{1+v^{2\nu}[f(x_c)/f(x_cv)]^6}} .
\]
This is \(\xi_\ell(x_R)/\xi_\ell(x_c)=\zeta\) with affine origin zero. The resulting \(b_R=\lambda R x_R^\ell/\ell=v_R^\ell\) obeys \(b_R=1+O(R^{-1})\) and \(\partial_p b_R=O(R^{-1})\) by the uniform matching estimate. The inverse stays in a positive compact set in \(v\), and the integrated density derivative is \(O(R^{-1})\) there.

Set \(h=|n_1|\), \(t=h/R\), \(Q=\lambda^2x^{2\ell}f^4\), \(\chi=x^{2r}f^{-2}/(Lc)^2\), \(q_L=h^2Q\), and \(q_T=(n_2^2+n_3^2)\chi\). Evolve the oscillator \(u''+(q_L+q_T)u=0\) in time \(dT/d\log x=L/y\) from data \((1,-i\omega_*)/\sqrt{2\omega_*}\) at \(x=1\), with \(\omega_*^2=(q_L+q_T)(1)\). At the exact slice the raw normalized potential of a row set \(A\) is
\[
 V_R(A;p,\zeta)=R^{-3}\sum_{n\in A}\frac{\pi}{\ell}(q_L-q_T/2)|u|^2 .
\]
Each positive \(h\) accounts for both signed rows \(n_1=\pm h\), with each transverse zero counted once per sign. The squared transverse cap is \(\lfloor R^2\rfloor-h^2\) for \(|n|\le R\) and \(\lceil R^2\rceil-1-h^2\) for \(|n|<R\). Write \(A(a)=\{1\le h<aR\}\) and \(A_{\mathrm{off}}=\{h>0\}\) in the chosen sphere. The moving band is \(A_R=A(a_R)\), \(a_R=R^{-1/20}\). Its cutoff is strictly \(h<R^{19/20}\), with an equality row assigned to the complement.

Use \(\Lambda_R(p)=2\int_{-\infty}^0\sqrt Q\, (L/y)\,d\log x\). An independent expression comes from \(z=(y-L)/(y+L)\), \(z_1=z(1)\), and \(\alpha=3\ell/2\). Here \((L/y)d\log x=(3/2)dz/z\) and \(x^{2/3}=4L^2z/(3(1-z)^2)\), so
\[
 \Lambda_R(p)=3\nu(1-z_1)^2\sum_{k\ge0}\frac{(k+1)z_1^k}{k+\alpha}.
\]
The pole is \(2\lambda_0/\ell\), \(\lambda_0=4/9\), plus a smooth function of \(\ell\) with bounded derivatives. Hence \(\Lambda_R'=-2\lambda_0 R/p^2+O(R^{-1})\). With \(N_R\) a nearest integer to \(\Lambda_R(3/2)/(2\pi)\) (either in a tie), let \(p_-\) be the unique exact root \(\Lambda_R(p_-)=2\pi N_R\) and \(p_+=p_-+R^{-3}\). Both lie in \([1,2]\) eventually and \(p_-=3/2+O(R^{-1})\). On this gap \(h|\Lambda_R(p)-2\pi N_R|=O(R^{-1})\) for \(h\le R\). Differentiating the charge gives \((\log J)'=[p(1-3p/(2R))(2-3p/(2R))]^{-1}\). Thus \(\rho_R=J(p_+)/J(p_-)=1+R^{-3}/3+O(R^{-4})\), eventually between \(1+R^{-3}/4\) and \(1+R^{-3}/2\).

## From the uniform derivative to the signed accumulation

Put \(B=15-36\log(3/2)>0\), \(K=64\pi/(243B)\), \(H=H_0^{(2)}=J_0-iY_0\), \(F_V(t)=(\pi^2/4)t^2|H(t)|^2\), and \(g(t)=(\pi^2/4)t^3\operatorname{Re}[H(t)^2]\). At \(\ell=0\) the transverse axis coefficient is \(B=9\int_1^2((y-1)/(y+1))^2\,dy\). The [uniform matching estimate](oblique-resonant-low-potential-estimates.md) supplies the potential derivative on every consecutive positive row range \(I\) after subtraction of the normalized \(F_V(b_Rt)\) sum:
\[
 \frac{4\pi\lambda_0}{3p^2B}\operatorname{Re}
 \left[\frac{1}{R}\sum_{h\in I}\frac{\pi^2}{4}t^3H(t)^2e^{ih\Lambda_R(p)}\right]
 +O(R^{-1/5}).
\]
The prefactor accounts for both longitudinal signs. The reflection and phase in the radial endpoint in that estimate have the same sign on both rows. The profile derivative is \(O(R^{-1})\) because \(t F_V'(b_Rt)\) is bounded and \(\partial_p b_R=O(R^{-1})\). The exact resonance therefore gives the raw and profile-subtracted divided differences \(K\int_0^a g+O(R^{-1/5})\) on \(A(a)\), \(K\int_a^1 g+O(R^{-1/5})\) on its off-plane complement, and \(K\int_0^1 g+O(R^{-1/5})\) on \(A_{\mathrm{off}}\). These errors are uniform in the two sphere conventions, \(\zeta\), and \(0<a<1\). Replacing the gap phases by \(1\) costs \(O(R^{-1})\) by boundedness of \(t^3|H|^2\). The row Riemann sums cost \(O(R^{-1})\) at every endpoint by integrability of \(g'\), whose small-\(t\) bound is \(O(t^2(1+|\log t|)^2)\).

Write \(M=\log(1/t)\). For \(0<t\le1\), \(1-t^2/4\le J_0\le1\) and \((\pi/2)Y_0=-(M+\log2-\gamma)J_0+S(t)\), with \(0\le S(t)\le t^2/4\) by the alternating harmonic-number series. For \(t\le1/16\), \(M\ge8/3\) and \((M-1/3)(1023/1024)-1/1024\ge5M/6\). Since \(\pi<10/3\), this yields \(Y_0^2-J_0^2\ge7M^2/64\). For fixed \(0<a\le1/16\) the low-band divided difference consequently tends to a value at most \(-7K\pi^2a^4\log^2(1/a)/1024\). The series more precisely gives \(g=-t^3[M^2+O(1+M)]\), and
\[
 \int_0^a t^3M^2\,dt=\frac{a^4}{4}\left[\log^2(1/a)+\tfrac12\log(1/a)+\tfrac18\right].
\]
For \(s_R=R^{-1/5}(\log R)^2\) the inherited derivative error is \(o(s_R)\). With \(\Delta\) denoting plus minus minus at the same label and \(R\), the result is
\[
 \frac{\Delta V_R(A_R)}{(p_+-p_-)s_R}\longrightarrow-\frac{\pi}{6075B},
 \qquad
 \frac{\Delta V_R(A_R)}{(\rho_R-1)s_R}\longrightarrow-\frac{\pi}{2025B}.
\]
In particular \(\Delta V_R(A_R)/(\rho_R-1)\le -\pi s_R/(4050B)\) eventually.

For \(I_1=\int_0^1 t^3(J_0^2-Y_0^2)\,dt\), the same series gives \(|Y_0|\le(2/\pi)(M+3/4)\). Together with \(J_0\ge3/4\), \(\pi>3\), and \(\int_0^1t^3(M+3/4)^2dt=17/64\), this gives \(13/576<I_1\le1/4\). The full off-plane and actual complementary divided differences each tend to \(K\pi^2 I_1/4>0\) by their own axis integrals. For fixed \(0<a\le1/16\) the complementary limit is strictly larger than the full off-plane limit. The signed share satisfies
\[
 \frac{\Delta V_R(A_R)}{s_R\,\Delta V_R(A_{\rm off})}
 \longrightarrow-\frac{1}{400\pi^2 I_1},
 \qquad
 \frac{\Delta V_R(A_R)}{\Delta V_R(A_{\rm off})}
 \le-\frac{s_R}{200\pi^2}\quad\text{eventually}.
\]

## Leading raw normalization and physical ratio

The current-one Hankel basis has diagonal potential \(F_V(b_Rt)+O(R^{-N})\) for every fixed \(N\). Indeed the longitudinal basis value at the slice is \(v_-=\sqrt{\pi}H(Z_R)/(2\sqrt{\ell\rho})\), with \(q_L=\ell^2\rho^2Z_R^2\), \(Z_R=b_Rt+O(R^{-N})\) and \(\rho=1+O(R^{-N})\). Substitution gives the \(\pi^2/4\) factor, and the transverse term is superpolynomially small on the off-plane. The unconjugated cross term is \(O(t^2(1+|\log t|)^2)+O(R^{-N})\). Above \(H_\star=\lceil R^{1/4}\rceil\), the prepared state has coefficient moduli \(1+O(1/h)\) and \(O(1/h)\) in this basis. Below it both are bounded. With \(O(R^2)\) transverse entries per signed row the normalized departure from the profile is \(O(R^{-1})\) above \(H_\star\) by summing \(t^2(1+|\log t|)^2/h\), and \(O(R^{-3}H_\star^3(1+\log R)^2)\) below it. Counting unit lattice squares gives \(\pi(R^2-h^2)+O(R+1)\) transverse entries per signed row. Bounded variation of \((1-t^2)F_V(t)\) and \(b_R=1+O(R^{-1})\) then give, at either endpoint,
\[
 V_\pm=2\pi\int_0^{a_R}(1-t^2)F_V(t)\,dt+O(R^{-1})
 \sim \frac{2\pi}{3}\,a_R^3\log^2(1/a_R)>0 .
\]
Here \(F_V(t)=t^2[M^2+O(1+M)]\). Dividing the signed increment by this raw baseline gives
\[
 \frac{V_+/V_--1}{a_R(\rho_R-1)}
 \longrightarrow-\frac{8}{27B},\qquad
 \frac{V_+}{V_-}\le1-\frac{4a_R}{27B}(\rho_R-1)\quad\text{eventually},
 \qquad
 1-\frac{V_+}{V_-}\sim\frac{8}{81B}R^{-61/20}.
\]

The result uses the uniform derivative and state matching on the exact common-affine fixture. The arithmetic replay independently checks the signed lattice geometry and rational constants, brackets sample exact phase roots, and evaluates Bessel integrals by integrating their power series against log moments. In the affine check, \(u=\sqrt{1+v^{2\nu}}-1\) makes the reduced density proportional to \([u(u+2)]^{\ell/\nu}\). For \(v\le2\), \(\log f(x_cv)\le(3/4)(x_cv)^{2/3}\) and \(\log(y/L)\le(3/2)(x_cv)^{2/3}\) bound the change in the tested normalized affine integrals by \(128 x_c^{2/3}\), well inside the displayed inverse brackets. The finite samples support the arithmetic. The uniform limits follow analytically from the R154 estimates. Scope is the bare massless potential on off-plane rows of this fixed preparation. The \(h=0\) plane and the longitudinal energy component \(L\) require separate estimates.

Run the accompanying standard-library arithmetic check from the repository
root with
`python3 -IBS experiments/quantum-geometry/radiation-bare-spherical-cutoff/oblique-resonant-low-potential-check.py`.
The [fixed output](oblique-resonant-low-potential-check.txt) records the finite
checks. The uniform estimates used in the limit are stated above.
