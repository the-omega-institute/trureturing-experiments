# Averaged null energy of a measurement shell

The linearized local semiclassical gravity model of Fedida and Kent updates a static energy density on the future cone of a position measurement. It supplies a singular stress on the same cone to conserve the complete source. The authors ask whether an averaged energy condition can fail in this model. For the centered outcome of their two-Gaussian geometry, the frozen-source approximation gives a negative complete null-line integral on the background. The positive ordinary density is included in the integral. [Fedida and Kent, §IX.1 and §XIII](https://arxiv.org/html/2611.24227v1#S9.SS1)

## Pullback to the null line

Use \(c=1\) and measure lengths with the Gaussian separation \(L=1\) in the numerical example. Put \(u=t-r\), \(v=t+r\), and \(\omega=\mathbf x/r\). With \(k=\partial_v=(1,\omega)/2\), the shell is \(T^{\rm sing}_{\mu\nu}=2S_{\mu\nu}\delta(u)\). The surface stress contains the density term \(\mu k_\mu k_\nu\), the mixed angular-current term, and tangential pressure \(p\).

For a null line \((t,x,y,z)=(s+\tau,s,b,d)\) with \(\tau>0\), its single crossing has
\[
s_*=\frac{b^2+d^2-\tau^2}{2\tau},\qquad R=s_*+\tau,\qquad
\left.\frac{du}{ds}\right|_*=\frac{\tau}{R}=1-\omega_x>0.
\]
Use the affine tangent \(N=(1,1,0,0)\). In the paper's coordinate normalization the shell contribution to \(\int T_{\mu\nu}N^\mu N^\nu ds\) is
\[
I_{\rm shell}
 =\frac{\mu}{2}(1-\omega_x)
   -2R\,j^A\partial_A\omega_x
   +2p(1+\omega_x).
\]
In particular, the density term includes both the factor of two in the source and the crossing Jacobian. To check it directly, \(k\cdot N=-(1-\omega_x)/2\), so \(2\mu(k\cdot N)^2\delta(u)\) integrates to \(\mu(1-\omega_x)/2\). The pressure numerator is \(2p(1-\omega_x^2)\). For \(\tau=9/10\), \(b=3/10\), and \(d=0\), the crossing is at \(s_*=-2/5\), \(R=1/2\) and \(\omega_x=-4/5\). [Fedida and Kent, Eqs. (223)–(227), (651)–(655)](https://arxiv.org/html/2611.24227v1#S8)

## Complete integral for two Gaussian packets

Take equal Born weights, common width \(\sigma=1/20\) and packet centers at \(0\) and \(L e_z\), with \(L\ge1\). Normalize the particle mass to one. The stationary density jumps from the incoherent half mixture of the two densities to the central density after the cone reaches each point. The Gaussian overlap is omitted as in the stationary source approximation in the paper. With \(A=(2\pi\sigma^2)^{-3/2}\), \(E=e^{-200L^2}\), and \(g(r)=e^{-200r^2}\), the radial jump along the crossing direction is \(\Delta\rho(r,\omega)=A(1-E)g(r)/2\). The angular Laplacian is \(-A E L^2 (400r)^2g(r)/2\) at \(\omega_z=0\). The current points along the projection of \(e_z\), so its contraction with \(N\) vanishes at this line. The current itself can be nonzero. [Fedida and Kent, Eqs. (259), (263), (268), (287)–(289)](https://arxiv.org/html/2611.24227v1#S9.SS1.SSS2)

Substituting the source coefficients at \(R=1/2\) gives
\[
\begin{aligned}
J_2 &= \int_0^{1/2} r^2 g(r)\,dr, &
J_{\rm a} &= \int_0^{1/2} (1-2r)(400r)^2 r^2g(r)\,dr,\\
I_{\rm shell}/A
 &= -\frac{18}{5}\left[(1-E)J_2-\frac{EL^2}{2}J_{\rm a}\right]
       -\frac{1-E}{40}e^{-50},\\
I_{\rm bulk}/A
 &=e^{-18}\left[\sqrt{\frac{\pi}{200}}-
       \frac{1-E}{2}\int_{-\infty}^{-2/5}g(s)\,ds\right].
\end{aligned}
\]
The first ordinary integral in the last row is the full central column. The subtraction accounts for the smaller mixed density before crossing.

This is strictly negative after adding the complete shell. In the interval \(0\le r\le1/20\), \(g(r)\ge1-200r^2\ge1/2\), so \(J_2\ge1/48000\). Also \(0\le J_{\rm a}\le40000 J_2\). For \(L\ge1\), both \(E\) and \(EL^2\) are at most \(2^{-32}\). The second bound uses \(L^2\le e^{L^2}\), giving \(EL^2\le e^{-199L^2}\). Therefore the bracket in the shell term is at least \(J_2/2\). The bulk is at most \(2^{-18}A\), since \(\sqrt{\pi/200}\le1\) and \(e\ge2\). The pressure term is nonpositive. In total,
\[
(I_{\rm bulk}+I_{\rm shell})/A
 \le 2^{-18}-\frac{18}{5(96000)}
 <-\frac{1}{30000}.
\]
At \(L=1\), the numerical integral in units of mass divided by separation squared is \(-0.286477927994788\). Its bulk contribution is \(+9.69570623824\times10^{-7}\), its shell-density contribution is \(-0.286478897565412\), and its shell-pressure contribution is \(-2.44926681310\times10^{-21}\).

## Compact support and physical interpretation

The sign can also be obtained with exactly disjoint densities in the fixed-background model. Replace each Gaussian by a nonnegative smooth radial packet with total mass one and support within radius \(1/10\) of its center. On the selected line the impact distances from both centers exceed \(1/10\), so the entire bulk integral vanishes. In the ball of radius \(1/2\) only the central packet contributes. Its radial mass integral is \(1/(4\pi)\), the angular derivative terms vanish, and the jump is zero at the crossing itself. Thus the total integral is exactly \(-9/(10\pi)\). This compact-source check does not rely on extending a Gaussian tail or on subtracting a positive reference stress.

For the Gaussian replay the static approximation is extended over the full background line. On a finite segment containing the crossing in the same frozen regime, the integral is at most the complete frozen value because truncation removes only nonnegative bulk. The paper justifies approximate stationarity over a finite window. Contributions from a dynamical apparatus and from the stress outside that window require separate control. The null line here belongs to the Minkowski background. The result gives the sign of the first-order Ricci focusing contribution on that line, using \(R_{\mu\nu}^{(1)}N^\mu N^\nu=8\pi G T_{\mu\nu}N^\mu N^\nu\). Extending it to complete geodesics of a nonlinear solution requires both a solution and control of the geodesic and all sources along it.

Run **`python3 ch39-measurement-shell-averaging.py`** from this directory. The replay uses the analytic Gaussian column and independent quadrature, checks the explicit Cartesian shell contraction, varies the impact parameter, and evaluates a line with nonzero angular-current and pressure contractions. It also checks that the equal-weight outcome average equals the no-jump bulk control.

The [finite optical readout](measurement-shell-optics.md) computes a local three-screen measurement of the Ricci kick and the calibration needed to distinguish its sign.
