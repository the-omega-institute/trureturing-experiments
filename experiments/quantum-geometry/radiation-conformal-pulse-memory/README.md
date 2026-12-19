# Retarded stress response after a homogeneous conformal pulse

In conformal time \(\eta>0\), take the flat radiation background \(a(\eta)=A\eta\), \(A>0\), and a minimally coupled massless scalar in the incoming conformal plane-wave vacuum. The spatial measure below is the continuum limit of the nonzero reciprocal modes of flat tori. For a real \(u\in C_c^\infty((a,b))\), \(0<a<b\), vary the scale factor by \(a_\lambda(\eta)=A\eta[1+\lambda u(\eta)]\). Use the same incoming state before the pulse. For \(\eta>b\), the two metrics and all their jets agree. Expectation differences there are differences between Hadamard states on the same local geometry, so all finite local stress counterterms cancel. This calculation gives a retarded matter response to a prescribed metric variation in the induced-expansion model. [Retarded stress kernel and linearized Einstein equation](https://arxiv.org/abs/gr-qc/0507073)

Define
\[
 V(s)=u''(s)+2u'(s)/s,\qquad
 I(\eta)=\int_a^b \frac{V(s)}{\eta-s}\,ds.
\]
The first-order differences in the Wick square, proper energy density, and stress trace on the post-pulse region obey
\[
\begin{aligned}
 \left.\partial_\lambda\langle\phi^2\rangle_\lambda\right|_0
   &=\frac{\hbar}{8\pi^2 A^2\eta^2} I(\eta),\\
 \left.\partial_\lambda\rho_\lambda\right|_0
   &=\frac{\hbar}{16\pi^2 A^4}
                      \left(-\frac{I'(\eta)}{\eta^5}
                                  +\frac{I(\eta)}{\eta^6}\right),\\
 \left.\partial_\lambda\langle T^\mu{}_\mu\rangle_\lambda\right|_0
   &=\frac{\hbar}{16\pi^2 A^4}
      \left(\frac{I''(\eta)}{\eta^4}-\frac{2I'(\eta)}{\eta^5}
                                     +\frac{2I(\eta)}{\eta^6}\right).
\end{aligned}
\tag{1}
\]
A nonzero pulse produces a trace response that is nonzero at some point in each post-pulse open interval. A nonnegative nonzero pulse gives a strictly positive energy density and trace response at every \(\eta>b\).

## Mode propagation

Write \(v_k=a_\lambda\chi_k\). Its equation is \(v_k''+(k^2-a_\lambda''/a_\lambda)v_k=0\), and the first variation of \(a_\lambda''/a_\lambda\) is \(V\). The incoming normalized mode is \(v_k^{(0)}=e^{-ik\eta}/\sqrt{2k}\). Duhamel's formula and its complex conjugate give
\[
 \delta v_k(\eta)=\int_a^b\frac{\sin(k(\eta-s))}{k}V(s)
                         \frac{e^{-iks}}{\sqrt{2k}}\,ds,\qquad
 \delta |v_k(\eta)|^2=\frac{1}{2k^2}\int_a^b V(s)\sin(2k(\eta-s))\,ds .
\]
On a compact post-pulse interval, the time derivatives of the difference, integrated over \(s\), decay at large \(k\) to every order by integration by parts in \(s\). At \(k\downarrow0\) the energy bilinears and differentiated Wick square are at worst \(O(k^{-1})\), by the small-argument bounds in the integral. These estimates justify passing from the rescaled reciprocal lattice to the continuum with measure \(4\pi k^2dk/(2\pi)^3\). The individually quantized homogeneous factor contributes to volume-averaged expectations by \(1/\mathcal V\) on a torus of coordinate volume \(\mathcal V\), provided its canonical reference data are held fixed.

To justify the first variation at the level of the renormalized difference, on \([a,b]\) the transfer of the plane-wave normalized data is smooth in \(\lambda\). On \(0<k\le1\), the bounded transfer for the undivided pair \((v,v')\) gives an \(O(k^{-1/2})\) bound on the data and their first parameter derivatives, which suffices for the above integrability. At large \(k\), start before the compact pulse in the exact plane wave. WKB transport across the pulse can be iterated to arbitrarily high order, and its start and end data match free modes to all orders, up to a unit phase. In the free-wave decomposition after the pulse the reflected coefficient and its first \(\lambda\)-derivative therefore decrease faster than any power of \(k^{-1}\), locally uniformly in \(\lambda\). This follows from the residual estimate in the plane-wave frame applied to the WKB approximation and its differentiated equation. The transmitted coefficient obeys the unit-current identity \(|\alpha|^2-|\beta|^2=1\). Thus in quadratic differences the diagonal term differs by \(O(|\beta|^2)\), and the interference term is rapidly decreasing. These estimates dominate differentiation under the mode integral.

The radial integral of the varied Wick square can be evaluated by first inserting \(e^{-\delta k}\) and then letting \(\delta\downarrow0\), using the direct integrated bounds above. The inner integral of \(\sin(2k(\eta-s))\) has Abel limit \(1/[2(\eta-s)]\), uniformly for \(\eta\) on compact post-pulse intervals. Including the radial factor gives the first line of (1).

The trace of the classical minimal massless stress is \(-\nabla_\mu\phi\nabla^\mu\phi=-\Box\phi^2/2\) on solutions. For the difference of renormalized traces on the common background the corresponding identity holds because the two-point difference is a smooth bisolution and the local anomaly cancels. Applying \(-\Box/2=(\partial_\eta^2+2\eta^{-1}\partial_\eta)/(2A^2\eta^2)\) to the homogeneous Wick square gives the third line of (1). Energy conservation then gives
\[
 (a^4\delta\rho)'=-\frac{a^4}{\eta}\delta\langle T^\mu{}_\mu\rangle .
\]
One can fix the energy integration constant directly. The first variation of \(|v_k'|^2+k^2|v_k|^2\) is zero after the pulse. This sum is \(k(|\alpha_k|^2+|\beta_k|^2)\) in the free-wave decomposition and the unit-current identity gives \(|\alpha_k|^2+|\beta_k|^2=1+2|\beta_k|^2\). The remaining conformal energy terms come from expanding \(|v_k'-v_k/\eta|^2\) and give \(-\eta^{-1}(\delta|v_k|^2)'+\eta^{-2}\delta|v_k|^2\). The integral of \(\hbar\,\delta|v_k|^2\) in the radial measure is \(\hbar I/(8\pi^2)\). Multiplying by \(1/2\) for the energy and dividing by \(a^4\) yields the second line of (1), which also satisfies the conservation identity.

## Nonvanishing and sign

Suppose the trace response vanished throughout some open interval after the pulse. The trace expression is analytic on the entire post-pulse region, so it would vanish there identically. The homogeneous trace equation has \(I(\eta)=c_2\eta^2+c_1\eta\) as its solutions. Since \(I=O(\eta^{-1})\), both constants are zero. Expanding \(1/(\eta-s)\) at infinity then gives \(\int_a^b s^nV(s)\,ds=0\) for all integers \(n\ge0\). Polynomial approximation on \([a,b]\) forces the continuous \(V\) to be zero. The only compactly supported solution of \((s^2u')'=s^2V=0\) is zero.

For the sign, set \(K_m(s)=(\eta-s)^{-m}\) with \(m\ge1\). Moving \(u''+2u'/s\) off the pulse gives
\[
 \int_a^b V(s)K_m(s)\,ds
 =\int_a^b u(s)\,(\eta-s)^{-m-2}
  \left[m(m+1)-2m\frac{\eta-s}{s}
                   +2\left(\frac{\eta-s}{s}\right)^2\right]ds .
\]
The quadratic bracket has minimum \(m(m+2)/2>0\), by completing the square. Thus \(I,-I',I''\) are all strictly positive for a nonnegative nonzero pulse. Equation (1) gives the signs of trace and energy. If the pulse is nonnegative, the leading coefficient at late time is \(I(\eta)\sim 2\eta^{-1}\int_a^b u(s)s^{-2}ds\), yielding positive proper energy and trace responses of order \(\eta^{-7}\). Local curvature variations vanish after the pulse even though both responses persist. Accordingly a retarded response model consisting solely of finitely many local metric derivatives cannot reproduce the computed matter polarization.

The first possible power of the tail can also be read from the pulse directly. The moments of \(V\) are
\[
 \mu_n=\int_a^b s^nV(s)\,ds
       =(n-1)(n-2)\int_a^b s^{n-2}u(s)\,ds,\qquad n\ge0 .
\]
In particular \(\mu_1=\mu_2=0\) for every compact pulse. If \(n\) is the first index with \(\mu_n\ne0\), the leading energy and trace are respectively
\[
 \frac{\hbar\mu_n(n+2)}{16\pi^2 A^4}\eta^{-n-7},
 \qquad
 \frac{\hbar\mu_n(n+2)(n+3)}{16\pi^2 A^4}\eta^{-n-7}.
\]
The allowed first indices are \(0,3,4,\ldots\). Each occurs for some compact real pulse. Indeed the independent functions \(s^{-2},s,s^2,\ldots\), restricted to any fixed smaller interval in \((a,b)\), give independent integration functionals on smooth compact tests there. For a finite initial segment of the moments, this independence makes the map to the corresponding finite real coordinate space surjective. Choose its target with all earlier possible moments zero and the selected moment nonzero. For example a generic pulse with \(\mu_0\ne0\) gives an \(\eta^{-7}\) tail. Cancelling \(\mu_0\) makes the decay at least \(\eta^{-10}\).

Consider the first variation of the trace-equation residual for a homogeneous semiclassical model with fixed local gravitational couplings, conserved classical radiation, the same incoming state and no additional post-pulse source. On the common post-pulse geometry the local gravitational term has zero variation, and classical radiation has zero trace. Requiring the variation of the full residual to vanish on any post-pulse interval then forces the pulse to be zero. This is a necessary condition on linearized return to the background. The existence of a self-consistent variation with a metric tail remains open.

## Positive late-time radiation at finite amplitude

Let the scale factor be any smooth positive \(a_*\) on \(\eta>0\) that equals \(A\eta\) outside \((a,b)\). Let \(Q=a_*''/a_*\) and quantize in the same incoming plane-wave state. Write the exact normalized outgoing mode as
\[
 v_k=(\alpha_k e^{-ik\eta}+\beta_k e^{ik\eta})/\sqrt{2k}.
\]
In the spatial continuum, the energy difference from the unpulsed reference satisfies
\[
  \lim_{\eta\to\infty} a_*^4(\eta)\,\Delta\rho(\eta)
    =\frac{\hbar}{2\pi^2}\int_0^\infty k^3|\beta_k|^2\,dk .
 \tag{2}
\]
The limit is strictly positive for every nontrivial pulse. On each fixed flat three-torus of coordinate volume \(\mathcal V\), the limit equals
\(\hbar\mathcal V^{-1}\sum_{\mathbf k\ne0}|\mathbf k||\beta_{|\mathbf k|}|^2\) and is also strictly positive for every nontrivial pulse.

The exact conformal oscillator energy \(|v_k'|^2+k^2|v_k|^2\) exceeds its incoming value by \(2k|\beta_k|^2\). Its energy-density prefactor \(\hbar/(2a_*^4)\) and the radial measure give (2). The other terms in \(a_*^4\Delta\rho\) involve \(-\eta^{-1}(\Delta |v_k|^2)'\) and \(\eta^{-2}\Delta |v_k|^2\). For \(k\ge1\), rapid decay of \(\beta_k\) makes their unweighted radial integrals uniformly bounded as \(\eta\) increases. The compact-potential transfer at \(k\le1\) gives bounded endpoint data for \(\sqrt{2k}v_k,\sqrt{2k}v_k'\) at \(b\). Its subsequent free propagation bounds their magnitudes by \(C(1+\min(\eta-b,k^{-1}))\) and \(C\), respectively. It follows that \(\beta_k=O(k^{-1})\). The radial integral of the differentiated square is bounded uniformly, using \(k(1+\min(\eta-b,k^{-1}))\) as the integrand bound. For the square itself, the corresponding bound \(k(1+\min(\eta-b,k^{-1}))^2\) gives at most \(O(1+\log(1+\eta))\) after integration. The powers of \(1/\eta\) in the energy make both terms vanish. On a fixed torus there is a positive minimum nonzero \(k\). Its homogeneous minimal massless mode contributes zero to the energy difference because its conserved canonical momentum determines its energy in the common outgoing geometry.

Vanishing of \(\beta_k\) for all \(k>0\) is equivalent to vanishing of the right reflection coefficient of the compact real potential \(Q\), extended by zero to the line. The solution that is \(e^{-ik\eta}\) on the left has incident and reflected right-side coefficients \(\alpha_k,\beta_k\). The quotient is \(\beta_k/\alpha_k\), with \(\alpha_k\ne0\) by the current identity. One reflection coefficient determines a real compactly supported potential, including any bound-state poles supplied by meromorphic continuation. The zero reflection coefficient is that of the zero potential. Thus \(Q=0\) and \(a_*=A\eta\) everywhere. The continuous integral in (2) can vanish only in this case. [Uniqueness from one reflection coefficient for compactly supported potentials](https://arxiv.org/abs/1201.1856)

For a fixed flat torus, put \(w(k,\eta)=\sqrt{2k}v_k(\eta)\) for real \(k>0\), and extend the solution in \(k\) by its incoming data \(w(k,a)=e^{-ika}\), \(\partial_\eta w(k,a)=-ik e^{-ika}\). The function
\[
  2ik\,\beta(k)=e^{-ikb}[\partial_\eta w(k,b)+ik w(k,b)]
\]
is entire of finite exponential type with a possible polynomial prefactor. This follows by the finite-interval Volterra equation using \(\sin(k(\eta-s))/k\) and \(\cos(k(\eta-s))\), whose integral iteration is bounded by a constant times \((1+|k|)^j e^{C|\operatorname{Im}k|}\) for a fixed finite \(j\). For example for \(|k|\ge1\), factor \(e^{|\operatorname{Im}k|(\eta-a)}\) from the Volterra bound before applying Gronwall. Regularity on the unit disk follows from the entire kernels and uniform convergence of the iterates there. Jensen's formula implies that a nonzero function with this growth has \(O(K)\) zeros in \(|k|\le K\), counting multiplicities. If it vanishes at zero, first remove its finite power of \(k\).

To count distinct radii for a general flat torus, choose two independent reciprocal vectors. The squared norm of their integer combinations is a fixed positive definite quadratic form in two integer coordinates. For each radius \(r\), the lattice points lie on an ellipse of shape independent of \(r\). Divide the ellipse into arcs of angular width \(c r^{-2/3}\) for a sufficiently small fixed \(c\). A triangle on one arc has area at most \(C r^2(c r^{-2/3})^3<1/2\): its chord length is \(O(r\Delta\theta)\), and the distance of the arc from that chord is \(O(r\Delta\theta^2)\). Three distinct points on the ellipse cannot be collinear, and an integer-coordinate triangle has area at least \(1/2\). Hence each small arc has at most two lattice points. A radius \(r\le K\) has at most \(O(1+K^{2/3})\) points, while the disk of radius \(K\) contains \(\Omega(K^2)\) points in the two-dimensional sublattice by comparison with the integer squares it contains. There are at least \(\Omega(K^{4/3})\) distinct radii. If the torus sum in (2) vanished, each would be a zero of \(2ik\beta(k)\). Jensen's bound would force the function to be identically zero. Inverse scattering uniqueness again gives a trivial pulse.

Equation (2) also obstructs exact return to the common semiclassical equation in the entire outgoing era if the classical radiation normalization and local couplings have the same values on both sides. With equal late geometry these terms cancel in the difference of the energy constraints. The incoming state, finite pulse, and common local conditions then produce a strictly nonzero residual for all sufficiently late times.


For the small-amplitude family \(a_\lambda=A\eta(1+\lambda u)\), the leading outgoing radiation coefficient is quadratic:
\[
 \lim_{\lambda\to0}\lambda^{-2}
       \left(\lim_{\eta\to\infty} a_\lambda^4\Delta\rho\right)
    =\frac{\hbar}{8\pi^2}\int_0^\infty k|\widehat V(2k)|^2\,dk ,
 \qquad \widehat V(p)=\int_a^b e^{-ips}V(s)\,ds.
\]
The outgoing Born coefficient is \(\partial_\lambda\beta_k|_0=\widehat V(2k)/(2ik)\) by expanding the sine in the Duhamel formula. The finite-interval derivative bound gives \(|\beta_k/\lambda|\le C/k\) below one, and smooth compact-potential scattering gives arbitrary inverse powers above one. Dominated convergence in (2) gives the result. Fourier injectivity and compact support make the coefficient positive for nonzero \(u\). In particular the first-order energy tail in (1) has zero limit after multiplication by \(a^4\), while a finite pulse leaves a positive radiation coefficient at second order.

## Trace memory at finite amplitude

In the continuum the finite-amplitude trace is eventually strictly positive for every nontrivial pulse. Set \(F(\eta)=a_*^2(\eta)\Delta\langle\phi^2\rangle\) and define
\[
 D=A^2\int_a^b[(As)^{-2}-a_*(s)^{-2}]\,ds .
\]
The zero-frequency solution with incoming data \(w(0,a)=1,\ \partial_\eta w(0,a)=0\) is
\(w(0,\eta)=a_*(\eta)[1/(Aa)-A\int_a^\eta a_*^{-2}ds]\). Hence it equals \(1+D\eta\) after the pulse. The trace difference on that region is
\[
 \Delta T^\mu{}_\mu=\frac{1}{2A^4}
          \left(\eta^{-4}F''-2\eta^{-5}F'+2\eta^{-6}F\right).
\]

To isolate the infrared contribution to \(F\), put \(U=w(k,b)\), \(Z=w_\eta(k,b)\), and \(\tau=\eta-b\). In the radial integral \(F=\hbar(4\pi^2)^{-1}\int_0^\infty k(|w|^2-1)dk\) the integrand is
\[
 k(|U|^2\cos^2(k\tau)-1)+|Z|^2\sin^2(k\tau)/k
      +2\operatorname{Re}(U\overline Z)\cos(k\tau)\sin(k\tau).
\]
The real potential gives \(U(-k)=\overline{U(k)}\) and \(Z(-k)=\overline{Z(k)}\). In particular \(|Z(k)|^2-D^2=O(k^2)\). Subtract \(D^2\chi(k)\sin^2(k\tau)/k\) using a smooth frequency cutoff \(\chi\) equal to one near zero and supported in a bounded interval. The remaining terms have smooth half-line Fourier coefficients, plus an integrable constant contribution. At large \(k\), their decay and that of their fixed frequency derivatives follow from smooth compact-potential scattering. The same WKB transfer estimate applies after differentiating in \(k\) on the finite propagation interval, by increasing its order to absorb each derivative. After \(j=1,2\) time derivatives of the remaining oscillatory terms, the amplitudes vanish at the origin to order at least \(j\). Integration by parts gives \(O(\tau^{-j-1})\).

Put \(J_\chi(\tau)=\int_0^\infty\chi(k)\sin^2(k\tau)\,dk/k\). Integration by parts in \(J_\chi'\) gives \(J_\chi'=1/(2\tau)\) plus a rapidly decreasing remainder, and \(J_\chi''=-1/(2\tau^2)\) plus such a remainder. Thus \(J_\chi=\frac12\log\tau+O(1)\). If \(D\ne0\), the leading trace is
\[
 \Delta T^\mu{}_\mu\sim \frac{\hbar D^2}{8\pi^2 A^4}\frac{\log\eta}{\eta^6}.
\]
If \(D=0\), \(\alpha_k,\beta_k\) are bounded at zero and \(F(\eta)\) tends to
\(F_\infty=\hbar(2\pi^2)^{-1}\int_0^\infty k|\beta_k|^2dk>0\). The same bounds on its differentiated oscillatory part give \(\Delta T^\mu{}_\mu\sim F_\infty/(A^4\eta^6)\).

On a fixed flat torus the corresponding \(F\) has a bounded nonzero-mode contribution with constant part \(F_{\rm c}=\hbar\mathcal V^{-1}\sum_{\mathbf k\ne0}|\beta_{|\mathbf k|}|^2/|\mathbf k|>0\). The other nonzero-mode terms are oscillatory with frequencies \(2|\mathbf k|\) and absolutely summable coefficients. For any \(\omega\in C_c^\infty((1,2))\) of unit integral, their average against \(\omega(s)\) at \(\eta=Rs\) tends to zero as \(R\to\infty\) by the Riemann–Lebesgue lemma and dominated summation. The homogeneous mode has outgoing form \(q+c/\eta\) with the same coefficient \(c\) as in the unpulsed solution, by conservation of its canonical momentum. Its contribution to \(F\) is therefore a linear combination of \(\eta,\eta^2\), and contributes zero trace. For the nonzero modes, use \(\eta^6\Delta T^\mu{}_\mu=(\eta^2F''-2\eta F'+2F)/(2A^4)\) and integrate by parts in \(s\) against \(\omega(s)\). The resulting test on \(F(Rs)\) has total integral \(2\), because the terms from the derivatives are total derivatives of compactly supported tests. It follows that the average of \((Rs)^6\Delta T^\mu{}_\mu(Rs)\) against \(\omega(s)\) tends to \(F_{\rm c}/A^4>0\).

Both trace conclusions obstruct an exact return to the same trace equation throughout the outgoing era even if the classical radiation normalization is allowed to change. Classical radiation has zero trace for every normalization.

## Replay

The companion compares the Stieltjes kernels with their integrated-by-parts forms, checks the Born coefficient by time stepping, and checks the zero-frequency slope and current identity across a finite pulse. Its final fixtures enumerate distinct reciprocal radii in rectangular examples. [Induced expansion model and its prescribed source](https://github.com/the-omega-institute/trureturing-experiments/blob/527ae238591cb57b6a5ab1f57227364f6c36015a/experiments/quantum-geometry/radiation-induced-expansion-window/README.md)

~~~sh
python3 -B ch39-radiation-conformal-pulse-memory.py
~~~
