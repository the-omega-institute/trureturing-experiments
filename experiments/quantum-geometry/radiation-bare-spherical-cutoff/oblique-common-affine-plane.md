# The zero longitudinal plane and the pure transverse sum

In the bare massless common-affine fixture of #3220 and #3263, the plane kinetic derivative is \(-\pi/p^2+O(R^{-1/5})\). The logarithmic derivative of the positive pure transverse sum on the plane, off the plane, and on the full sphere is \((4R/p^2)\log R+O(R)\). The estimates are uniform for \(p,\zeta\in[1,2]\) and either sharp sphere as real \(R\to\infty\). All charge derivatives below hold \(R,\zeta\) and the lattice index fixed. The plane and transverse conclusions use the transverse-plane endpoint estimate and positive-row state matching from #3220. The optional combination with the #3263 longitudinal result retains its positive-row premises. [#3220 matching](oblique-resonant-low-potential-estimates.md) · [#3263 longitudinal rows](oblique-low-longitudinal.md)

## Fixture and exact inverse

Use \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), and ray transverse momentum \((1,0)\). Set
\[
\ell=p/R,\quad \nu=1-3\ell/2,\quad L=1/\nu,\quad r=1-\ell/2,\quad
y(x)=\sqrt{L^2+3x^{2/3}},\quad f(x)=((y+L)/(2L))^\nu,
\quad c=f(1)^{-1},\quad \lambda=c^2/L.
\]
The ray longitudinal momentum is \(\beta(x_c)\), with \(\beta(x)=x^\nu/(c^3 f^3)\), \(x_c=(\ell/(R\lambda))^{1/\ell}\). Rescaling the affine integral by \(x=x_cv\) gives the exact density and inverse
\[
g(v;p)=\frac{v^{1-\ell}(L/y(x_cv)) f(x_cv)^{-2}}
                  {\sqrt{1+v^{2\nu}[f(x_c)/f(x_cv)]^6}},\qquad
G(v;p)=\int_0^v g(a;p)\,da,\qquad G(v_R;p)=\zeta G(1;p).
\]
Write \(s_c=\log x_c\), \(x_R=x_cv_R\), \(s_R=\log x_R\), and \(b_R=v_R^\ell\). The exact derivative is
\[
(v_R)_p=\frac{\zeta G_p(1;p)-G_p(v_R;p)}{g(v_R;p)},\qquad
(s_R)_p=-s_c/p+(R/p)(1/p-\lambda_p/\lambda)+(v_R)_p/v_R .
\]
Here \(G_p\) differentiates at fixed upper limit. On bounded \(v\)-intervals the smooth geometric factors differ from their \(x=0\) values by \(O(x_c^{2/3})\), with charge derivatives \(O(x_c^{2/3} R\log(2+R))\). The explicit powers yield an integrable bound \(C R^{-1}(1+|\log v|)v^{11/12}\) on \(0<v\le1\), and \(C/R\) on compact intervals away from zero. The limiting density is \(v/\sqrt{1+v^2}\). It brackets the inverse for the entire label box on a fixed compact interval with density bounded below there. This proves
\[
v_R=\sqrt{[1+\zeta(\sqrt 2-1)]^2-1}+O(R^{-1}),\quad
(v_R)_p=O(R^{-1}),\quad b_R=1+O(R^{-1}),\quad (b_R)_p=O(R^{-1}).
\]
The exact formula \(s_c=(R/p)[\log(p/\lambda)-2\log R]\) gives \(s_R\le -c_0 R\log R\) with some \(c_0>0\) and \((s_R)_p=(2R/p^2)\log R+O(R)\). At \(\zeta=1\), \(v_R=b_R=1\) and \((b_R)_p=0\) identically. As \(\zeta\downarrow0\) at fixed \(R,p\), \(g(v;p)\sim v^{1-\ell}\) gives \(v_R\sim[(2-\ell)\zeta G(1;p)]^{1/(2-\ell)}\).

## Modes, caps, and exact charge derivatives

Set \(h=|n_1|\), \(M^2=n_2^2+n_3^2\), \(Q=\lambda^2x^{2\ell}f^4\), \(\chi=x^{2r}f^{-2}/(Lc)^2\), and \(T(1)=0,\ dT/d\log x=L/y\). Primes on states mean \(T\)-derivatives. Evolve \(u''+\omega^2u=0\), \(\omega^2=h^2Q+M^2\chi\), from \((u,u')_*=(1,-i\omega_*)/\sqrt{2\omega_*}\) at \(x=1\), where \(\omega_*=\sqrt{h^2+M^2}/L\). The current \(-2\operatorname{Im}(\bar u u')=1\) implies \(u\ne0\) on the trajectory. With \(z=(y-L)/(y+L)\), \(z_1=z(1)\), integration gives
\[
z=z_1e^{2T/3},\qquad T=\log x+3\log\frac{1-z}{1-z_1},\qquad
\omega^2=\frac{h^2e^{2\ell T}+M^2e^{2rT}}{L^2}
          \left(\frac{1-z_1}{1-z_1e^{2T/3}}\right)^4 .
\]

Use \(C_R=\lfloor R^2\rfloor\) for the inclusive sphere and \(C_R=\lceil R^2\rceil-1\) for the strict sphere. Write \(d(k)=\#\{(a,b)\in\mathbb Z^2:a^2+b^2=k\}\). The plane uses \(d(k)\) for \(1\le k\le C_R\). Each positive \(h\) uses \(2d(k)\) for \(0\le k\le C_R-h^2\), with \(d(0)=1\). The factor \(M^2\) kills the axial weight in the pure transverse sum. The plane excludes the homogeneous mode. The plane moments \(N_R=\sum d(k)\), \(S_R=\sum k d(k)\) satisfy \(N_R=\pi R^2+O(R)\), \(S_R=\pi R^4/2+O(R^3)\). Indeed the unit squares about the disk points enclose the disk of radius \(R-\sqrt{2}/2\) up to null boundaries and lie in the disk of radius \(R+\sqrt{2}/2\). Their area is \(N_R+1\), and their squared-radius moment is \(S_R+(N_R+1)/6\). At integer \(R^2\) the inclusive-minus-strict increments of those lattice moments are \(d(R^2)\) and \(R^2d(R^2)\). The two caps agree at noninteger \(R^2\).

Let \(T_R=T(x_R)\), \(Y=\partial_p u|_T\), and \(\dot T_R=\partial_p T_R\). Differentiate the oscillator and the prepared state to get
\[
Y''+\omega^2Y=-(\partial_p\omega^2|_T)u,\qquad
(Y,Y')_*=\tfrac12(\partial_p\log\omega_*)(-u_*,u'_*) .
\]
Consequently the slice jets of \(u,u'\) are \(Y+\dot T_Ru'\) and \(Y'-\dot T_R\omega^2u\). For \(E_0=\pi/(pR^2)\sum_{h=0}|u'(T_R)|^2\), this gives the exact identity
\[
\partial_p E_0=-E_0/p+\frac{2\pi}{pR^2}
\sum_{k=1}^{C_R}d(k)\operatorname{Re}\{\overline{u'_{\sqrt{k}}}
 (Y'_{\sqrt{k}}-\dot T_R\omega_{\sqrt{k}}^2u_{\sqrt{k}})\}_{T_R}.
\]
For \(A\) the plane, off-plane, or full sphere, set \(W_A=\sum_A M^2|u(T_R)|^2\). Then
\[
P_A=\frac{\pi e^{2rs_R}}{pR^2(Lc f(x_R))^2}W_A,\qquad
\partial_p W_A=2\sum_A M^2\operatorname{Re}\{\bar u(Y+\dot T_Ru')\}_{T_R},
\]
\[
\partial_p\log P_A=-1/p+2r(s_R)_p+2r_ps_R
 -2\partial_p\log(Lc f(x_R))+(\partial_p W_A)/W_A .
\]
The logarithm applies whenever \(A\) includes a nonzero transverse weight. The normalized plane longitudinal-energy and potential components are \(E_0\) and \(-P_0/2\). For the matched oblique component, signed reflection kills odd cross terms and transverse interchange equates the two quadratic transverse sums. The result is \(E_0+wP_0/2\) with \(w=\beta(x_R)^2/[\beta(x_c)^2+\beta(x_R)^2]\).

## Uniform plane transfer

Put \(q=\log(2+R)\), and for \(M\ge1\) shift to \(t=T+(\log M)/r\), with preparation \(t_*=(\log M)/r\). On \(0\le t\le t_*\), \(\omega_M\asymp e^{rt}\), and its fixed-order logarithmic time derivatives are bounded. One \(\ell\)-derivative in these estimates costs \(C\log(2M)\) because the only shifted geometric argument is \(z_1 M^{-2/(3r)}e^{2t/3}\le z_1<1\).

In optical time \(d\tau=\omega_M dt\), \(U=\sqrt{\omega_M}u\) satisfies \(U_{\tau\tau}+(1+V_o)U=0\) with \(V_o=3\omega_M'{}^2/(4\omega_M^4)-\omega_M''/(2\omega_M^3)\). In the free optical columns with phases \(e^{\mp i\Phi(t)}\), \(\Phi=\int_0^t\omega_M\), the transfer matrix in \(t\) is \(O(1/\omega_M)\). Its derivative has integrated norm \(O(\log^2(2M))\). The derivative of its phase-independent factor costs \(C\log(2M)/\omega_M\), while \(|\Phi_\ell(t)|\le C\log(2M)e^{rt}\) gives \(C\log(2M)\) per unit time for the phase term. The moving endpoint costs \(O(\log(2M)/M)\). The free coefficients at preparation before inserting phases are \(a_*=1-b_*\) and \(b_*=-i\omega_M'(t_*)/(4\omega_M(t_*)^2)\), with \(b_*\) and its total \(\ell\)-derivative \(O(M^{-1})\). Dividing the state by the common unit phase \(e^{i\Phi(t_*)}\) gives preparation coefficients \(a_*,b_*e^{-2i\Phi(t_*)}\). Their derivatives are \(O(\log(2M))\) since the large phase derivative multiplies \(b_*\). Variation of constants now gives bounded gauged data at \(t=0\), with derivatives \(O(\log^2(2M))\).

For \(t\le0\), use the affine coefficients \(u=a+td,\ u'=d\). Their generator is
\[
\omega_M^2\begin{pmatrix}t&t^2\\-1&-t\end{pmatrix}.
\]
The generator and its \(\ell\)-derivative are bounded by \(C(1+t^2)e^{2rt}\) and \(C(1+t^2)(1+|t|+\log(2M))e^{2rt}\). Integrating the coefficient equation and its derivative gives limiting coefficients \((A_M,D_M)\) with bounded norm and derivatives \(O(\log^2(2M))\). The integral over \((-\infty,t]\) bounds the errors in \(u=A_M+D_Mt\) and \(u'=D_M\), and their jets, by \(e^{2rt}\) times fixed polynomials in \(|t|+\log(2M)\). The gauge preserves both \(|D_M|^2\) and its derivative. Use the pinned transverse-plane estimate \(|D_M|^2=r/\pi+O(M^{-1/5})\), from matching to the current-one order-zero Hankel solution (equation (8) of the [pinned README](README.md)). The estimate on the derivative used here comes from the transfer just proved.

At the slice, \(t=s_R+O(q)\) and \(\partial_p(t-s_R)=O(q/R+x_R^{2/3}Rq)\). The tails are therefore \(O_N(R^{-N})\) after summation, also in \(C^1_p\), for every \(N\). In particular
\[
E_0^{\rm end}=\frac{\pi}{pR^2}\sum_{k=1}^{C_R}d(k)|D_{\sqrt{k}}|^2,\qquad
\partial_p E_0^{\rm end}=-E_0^{\rm end}/p+
 \frac{\pi}{pR^3}\sum_{k=1}^{C_R}d(k)\partial_\ell |D_{\sqrt{k}}|^2 .
\]
The derivative sum costs \(O(q^2/R)\) with its prefactor. The pinned undifferentiated errors, summed by transverse annuli, cost \(O(R^{-1/5})\) in \(E_0^{\rm end}\). Together with \(r=1+O(R^{-1})\) and the lattice moment this proves
\[
E_0=\pi/p+O(R^{-1/5}),\qquad \partial_p E_0=-\pi/p^2+O(R^{-1/5}).
\]

The kinetic identity \(\partial_T|u'|^2=-\omega_M^2\partial_T|u|^2\) gives the exact slice correction
\[
E_0-E_0^{\rm end}=-\frac{\pi}{pR^2}\sum_{k=1}^{C_R}d(k)
 \int_{-\infty}^{T_R}\omega_{\sqrt{k}}^2\,\partial_T|u_{\sqrt{k}}|^2\,dT .
\]
For \(T=T_R-b\), \(b\ge0\), the frequency-squared ratio is \(e^{-2rb}(1+O(x_R^{2/3}))\). The affine state gives \(\partial_T|u|^2=2|D_M|^2(s_R-b)+O(q)\); the tail is uniformly absorbed by its exponential bound even when \(b\) grows. Integrating against \(e^{-2rb}\) uses the same exact positive moment \(\sum k d(k)|D_{\sqrt{k}}|^2\asymp R^4\) as \(W_0\). The relative error is \(O(q/|s_R|)=O(R^{-1})\), so
\[
 E_0-E_0^{\rm end}=\frac{P_0}{r|s_R|}(1+O(R^{-1})) .
\]
This excess is eventually positive. At the affine origin \(x_R\to0,\ T_R\to-\infty\). For each fixed mode both terms in \(\omega^2\) decay exponentially in \(T\), so affine coefficient limits imply \(P_A\to0\) and \(E_0\to E_0^{\rm end}\).

## Pure transverse moments

The plane affine state gives \(W_0=s_R^2\sum k d(k)|D_{\sqrt{k}}|^2(1+O(R^{-1}))\) and \((\partial_p W_0)/W_0=O(1)\), using \((s_R)_p/s_R=O(1)\) and the gauged slope jets. The weighted endpoint error is \(O(R^{4-1/5})\), by annuli. Hence
\[
P_0=\frac{\pi r}{2pL^2c^2}R^2 s_R^2x_R^{2r}(1+O(R^{-1/5})).
\]
Keep the exact \(x_R^{2r}\) in this equivalent. Its logarithmic derivative \(2r(s_R)_p+2r_ps_R\) supplies the leading \(4R\log R/p^2\), with the second term \(O(q)\). The other explicit factors cost \(O(1)\) in the derivative.

For positive \(h\), use the small-slice Hankel column in #3220 exact slice matching,
\[
v_-=\frac{\sqrt{\pi}}{2\sqrt{\ell\rho}}H_0^{(2)}(Z_R),\qquad
Z_R=(h/R)(1+O(R^{-1})),\quad (Z_R)_p=O((h/R)/R),
\]
where \(\rho-1=O_N(R^{-N})\) in \(C^1_p\). Write \(J_h=1+\log(R/h)\). Both \(|v_-|^2\) and \(v_-^2\), and their charge derivatives, are \(O(R J_h^2)\) by the order-zero Hankel estimates. The current-one matched coefficient pair is bounded for all \(h\ge1\). For \(h\ge H_*=\lceil R^{1/4}\rceil\) the reflected coefficient is \(O(1/h)\) and the incident modulus squared is \(1+O(h^{-2})\). For fixed \(a>0\), the portion \(h/R\ge a\) thus gives an ordinary Riemann sum with the incident Hankel modulus. Per positive row the transverse lattice weight is \(O(R^4)\), including both signs. The omitted scaled moment has limsup bounded by \(C a(1+|\log a|)^2\), by summing \(J_h^2/R\) on \(h<aR\). Taking \(a\downarrow0\) yields, uniformly,
\[
\frac{W_{\rm off}}{R^6}=\frac{\pi I_T}{4p}+o(1),\qquad
I_T=\int_{|v|\le1}(v_2^2+v_3^2)|H_0^{(2)}(|v_1|)|^2\,d^3v>0 .
\]
The logarithmic singularity at \(v_1=0\) is integrable. The plane moment has leading \(2R^6(\log R)^2/p^2\). Cancelling the common factor in \(P_A\) gives
\[
P_{\rm full}=P_0(1+O(q^{-2})),\qquad
(\log R)^2P_{\rm off}/P_0=\pi p I_T/8+o(1).
\]

For the charge derivative of the off-plane sum, use the differentiated state matching of #3220 in its free optical gauge on \(1\le h<H_*\) and corrected optical gauge on \(h\ge H_*\). The gauged coefficient derivatives are \(O(q^3)\). The removed phase has derivative \(O(hR)\) and enters the squared modulus only in the interference, multiplied by the reflected modulus. These bounds follow in the bottom rows from \(\omega\ge ch\), the integrable optical residual, and \(\partial_p\Phi=O(q^2)\) in the free optical transfer. The high rows use the corrected columns and the \(O(1/h)\) reflected coefficient. Combining these bounds with the two slice quadratic forms gives
\[
|\partial_p W_{\rm off}|
 \le C R^5\left[(q^3+R)\sum_{h\ge H_*}^{\lfloor R\rfloor} J_h^2
       +\sum_{h<H_*}J_h^2(q^3+hR)\right]=O(R^7),
\]
using \(\sum_{h=1}^{\lfloor R\rfloor}J_h^2=O(R)\) and \(R^6q^2H_*^2=O(R^7)\). Thus \((\partial_p W_{\rm off})/W_{\rm off}=O(R)\). The same bound holds for the full sum by positivity and the separate plane bound. The exact logarithmic derivative then gives
\[
 \partial_p\log P_A=(4R/p^2)\log R+O(R),
 \qquad A=0,\ {\rm off},\ {\rm full}.
\]
All these \(P_A\) increase eventually at fixed label, while \(E_0\) and the plane potential \(-P_0/2\) decrease. The absolute \(P_A\) and their charge derivatives are superpolynomially small on this label box. [#3220 exact slice and optical transfer estimates](oblique-resonant-low-potential-estimates.md)

## Exact #3220 phase and the charge gap

The inherited carrier is \(e^{ih\Lambda_R(p)}\) for both signs of \(n_1\). The plane has \(h=0\), so its carrier is identically one. With \(\alpha=3\ell/2\), the change \(a=e^T\) in the longitudinal optical integral gives
\[
\Lambda_R(p)=2\nu\int_0^1 a^{\ell-1}
      \left(\frac{1-z_1}{1-z_1a^{2/3}}\right)^2 da
   =3\nu(1-z_1)^2\sum_{k\ge0}\frac{(k+1)z_1^k}{k+\alpha},
\qquad z_1=\frac{\sqrt{1+3\nu^2}-1}{\sqrt{1+3\nu^2}+1}.
\]
The series follows by positive termwise integration. For uniqueness of each resonance let \(m=\sqrt{1+3\nu^2}\), \(u=a^{2/3}\). Since \(z_{1,\nu}=2z_1/(\nu m)\),
\[
\partial_\nu\log\!\left[\nu\left(\frac{1-z_1}{1-z_1u}\right)^2\right]
 =\frac{1}{\nu}-\frac{2z_{1,\nu}(1-u)}{(1-z_1)(1-z_1u)}
 \ge \frac{1-2(m-1)/m}{\nu}>0\qquad(0<\nu<1).
\]
Since \(\nu\) decreases and \(\ell\) increases with \(p\), the phase is strictly decreasing. The pole is \(2\lambda_0/\ell\), \(\lambda_0=4/9\), with a smooth remainder at \(\ell=0\) by the convergent series. Thus \(\Lambda_R'=-2\lambda_0 R/p^2+O(R^{-1})\). Choose the nearest winding \(N\) to \(\Lambda_R(3/2)/(2\pi)\) and define the exact \(p_-\) by \(\Lambda_R(p_-)=2\pi N\), \(p_+=p_-+R^{-3}\). Monotonicity and the derivative scale give \(p_-=3/2+O(R^{-1})\) and existence in the interior for large \(R\). Integration of the uniform charge derivatives along this exact gap yields
\[
\frac{E_0(p_+)-E_0(p_-)}{R^{-3}}\ \longrightarrow\ -4\pi/9,\qquad
\frac{R^2}{\log R}\log\frac{P_A(p_+)}{P_A(p_-)}\ \longrightarrow\ 16/9
\quad(A=0,{\rm off},{\rm full}).
\]
The #3263 periodic positive-row formula uses its own crossover phase \(\Theta_R\). Under its positive-row premises, the plane adds \(-\pi/p^2+O(R^{-1/5})\) to the raw longitudinal-energy charge derivative, independently of either carrier. [#3220 exact resonance](oblique-resonant-low-potential.md) · [#3263 crossover formula](oblique-low-longitudinal.md)

## Replay scope

Run the replay beside this note with Python 3. It counts the plane and positive-row signed moments by multiplicities and independently by integer disk slicing for six radii under both caps. At \(R=3,17\) it also directly enumerates the signed triples off the plane. For \(R=256,4097/4,1048576\), it encloses the exact winding, \(p_-\), and \(R^2(\Lambda_R(p_+)-2\pi N)\) using only rational arithmetic. A dyadic square-root bracket bounds \(z_1\), Machin's identity and alternating series bound \(\pi\), and the omitted positive sum inside the phase prefactor is at most \(2z_1^{81}/(1-z_1)\). The printed intervals are rounded outward. The inherited #3220 and #3263 arithmetic scripts can also be replayed against their recorded output. The #3263 replay exercises rational test states and its conditional first-harmonic enclosure.

The C++20 probe uses long-double Simpson quadrature for the inverse and RK4 for the plane state and its fixed-\(T\) sensitivity. It integrates to the numerically evaluated \(T_R\) and includes the moving-limit chain terms. The six outputs use \(p=3/2\), both caps, and \((R,\zeta)=(24,1),(40,2),(161/4,3/2)\). Centered differences, current, and step refinement are floating-point diagnostics. Their scope is \(E_0,P_0\) at those finite samples. The uniform derivative and the off-plane claims use the analytic transfer above.

```sh
probe_dir=$(mktemp -d)
python3 -IBS oblique-common-affine-plane-check.py > "$probe_dir/replay.txt"
cmp "$probe_dir/replay.txt" oblique-common-affine-plane-check.txt
python3 -IBS oblique-resonant-low-potential-check.py > "$probe_dir/potential.txt"
cmp "$probe_dir/potential.txt" oblique-resonant-low-potential-check.txt
python3 -IBS oblique-low-longitudinal-check.py > "$probe_dir/longitudinal.txt"
cmp "$probe_dir/longitudinal.txt" oblique-low-longitudinal-check.txt
c++ -std=c++20 -O3 -Wall -Wextra -pedantic oblique-common-affine-plane-probe.cpp -o "$probe_dir/plane-probe"
"$probe_dir/plane-probe"
```
