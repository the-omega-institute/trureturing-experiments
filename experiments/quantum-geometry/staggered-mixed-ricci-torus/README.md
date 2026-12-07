# Fixed and tuned periodic boxes for the unequal-mass resonance

The fixed-mass spatial Ricci branch can occur in finite periodic grids whose physical longitudinal size varies by order the square of the spacing. Holding the entire physical box fixed detunes the corresponding continuum-resonant mode labels at every positive strict-CFL mesh. The calculations below specify the momenta and retain the same integer labels in both boxes. [Continuous-momentum branch](https://github.com/the-omega-institute/trureturing-experiments/pull/1522) · [Research issue #1526](https://github.com/the-omega-institute/trureturing-experiments/issues/1526)

## Fixed physical box

Fix \(m_h>m_l>0,\ P>0\), let \(H_*=\sqrt{m_h^2+P^2}\), and put \(\Delta=m_h^2-m_l^2\), \(K_*=\Delta/(2H_*)>0\). Take the heavy scalar momentum along \(y\), the graviton momentum along \(x\), and the light scalar momentum equal to their difference. With \(L_y=2\pi/P\) and \(L_x^*=2\pi/K_*\), the positive fundamental integer labels give momenta \((0,P,0)\), \((K_*,0,0)\), and \((-K_*,P,0)\), respectively. They obey the continuum relation \(H_*=\sqrt{m_l^2+P^2+K_*^2}+K_*\).

At spatial spacings \(a_x,a_y>0\), write \(P_a=2\sin(a_yP/2)/a_y\), \(K_a=2|\sin(a_xK_*/2)|/a_x\), \(H=\sqrt{m_h^2+P_a^2}\), and \(W=\sqrt{m_l^2+P_a^2+K_a^2}\). Then \(H\le H_*\) and \(K_a<K_*\), so \(\Delta>2HK_a\). Squaring the positive \(H-K_a\) shows that \(H>W+K_a\). The spatial-only gap satisfies
\[
 \delta_0=H-W-K_a
  =\frac{\Delta-2HK_a}{H-K_a+W}
  \ \ge\ \frac{\Delta}{2H}-K_a
  \ \ge\ K_*-K_a>0.
\]
The retained nonzero output mode has \(K_a>0\).

The principal physical frequency for a positive spatial energy \(x\) is \(F_\tau(x)=(2/\tau)\arcsin(\tau x/2)\). Strict CFL gives \(H<2/\tau\). The function has derivative at least one, and \(F_\tau(x)-x-\tau^2x^3/24\) is convex with value zero at the origin. Such a convex function is superadditive on the nonnegative part of its interval because its value divided by \(x\) is nondecreasing. Consequently the physical detuning is bounded by
\[
 F_\tau(H)-F_\tau(W)-F_\tau(K_a)
  \ \ge\ \delta_0+\frac{\tau^2}{8}\,W K_a(W+K_a).
\]
Thus the phase equality fails even when the box supports the required continuum momenta exactly. With spacing ratios fixed under refinement, the detuning is positive and of order the square of the spacings by this bound and the sine and inverse-sine Taylor expansions. In the principal spatial range, \(K_*-K_a\ge a_x^2K_*^3/30\), from \(1-\sin z/z\ge 2z^2/15\) for \(0<z\le\pi/2\). Writing \(W_*=H_*-K_*\) and letting \(h\) be the largest spacing or time step, the leading terms are
\[
 \delta_\tau=\frac{a_y^2P^4K_*}{24H_*W_*}+\frac{a_x^2 H_* K_*^3}{24W_*}
               +\frac{\tau^2H_*W_*K_*}{8}+O(h^4).
\]

## Exact resonance by tuning the length

Keep the physical transverse period and its fundamental momentum \(P\). Use \(N\) cells on each axis, \(L_z=L_y\), and \(\tau=L_y/(4N)\). Put \(r=\pi/N\) and \(s=\tau^2/4\). The transverse staggered symbol stays \(P_a=P\sin r/r\). Define \(A=m_l^2+P_a^2,\ B=m_h^2+P_a^2,\ u=\Delta^2/(4B)\). For sufficiently large \(N\), the small root \(U\in(u,2u)\) of
\[
 u-U+sU(U+A)=0
\]
gives the exact principal phase equality for longitudinal symbol \(\sqrt U\). The small-branch bounds \(U<B\) and \(2sBU<\Delta\) restore the branch of the unsquared phase law. Choose the physical longitudinal length
\[
  L_x(N)=\frac{2N\sin r}{\sqrt U}.
\]
Its first finite-grid Fourier mode has angle \(2r\) and spatial difference symbol \(\sqrt U\) exactly. This retains the integer labels. The physical longitudinal momentum becomes \(2\pi/L_x(N)\).

Since \(P_a^2=P^2+O(N^{-2})\) and \(U-u=sU(U+A)\), one has \(U=K_*^2+O(N^{-2})\) and \(L_x(N)=L_x^*+O(N^{-2})\). The sign is strict. Since \(U>u\ge K_*^2\) and \(N\sin r<\pi\), the tuned box is longitudinally shorter. In terms of the original longitudinal spacing \(a_x^0=L_x^*/N\), expansion of the small-root equation gives
\[
  \frac{L_x(N)}{L_x^*}
  =1-\frac{a_y^2P^4}{24H_*^2}-\frac{(a_x^0)^2K_*^2}{24}-\frac{\tau^2W_*^2}{8}+O(N^{-4}).
\]
These three contributions come from the transverse energy, the longitudinal sine symbol, and the time-step phase, respectively. The transverse weights are both \(1/16\). The longitudinal weight tends to \((L_y/(4L_x^*))^2\), so the tuned meshes inherit strict CFL whenever the limiting weight sum is less than one.

The spatial curvature coefficient for unit plus polarization is \(U(\sin(2r)/a_y)^2/(2\sqrt2)\). Its limit is \(K_*^2P^2/(2\sqrt2)\) with error \(O(N^{-2})\). Spacetime Ricci has zero TT coefficient on each of the same massless shells. The comparison concerns the displayed mode labels. It leaves possible resonances of other mode families and the nonlinear dynamics open.

## Exact finite-period replay

Use \(m_h=3,\ m_l=2,\ P=4,\ K_*=1/2\) and grid periods \(N=8,16,32,64,128\). A rational enclosure of \(\pi\) follows from Machin's identity. Alternating series and rational square-root enclosures certify the gap, principal root, tuned box length, strict CFL and spatial curvature coefficient. Only the printed approximations use floating-point arithmetic. The coefficient tends to \(\sqrt2\).

~~~sh
python3 ch39-mixed-ricci-torus.py
~~~
