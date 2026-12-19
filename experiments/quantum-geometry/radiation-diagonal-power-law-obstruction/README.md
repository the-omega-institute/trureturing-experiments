# Semiclassical obstruction to differentiable diagonal power-law endpoints

Consider a four-dimensional diagonal Bianchi I spacetime with compact spatial torus and
\[
 a_i(t)=a_{i,0}\,t^{p_i}A_i(t^\nu),\qquad 0<p_i<1,\quad \nu>0,
 \quad A_i(0)=1 .
\]
The \(A_i\) extend smoothly and positively to zero. Use a minimally coupled free real scalar field of fixed mass in a fixed Hadamard state on the regular region. Write \(p=\sum_i p_i\), \(Q=\sum_i p_i^2\), \(V=\prod_i a_i\), \(L_0=\prod_i a_{i,0}\). The classical sources are a conserved comoving radiation density and a conserved homogeneous stiff scalar charge. Allow fixed finite gravitational couplings multiplying the Einstein tensor, the metric, and all four-dimensional curvature-squared variations. The constraint and evolution equations impose additional asymptotic conditions on this class.

## Local logarithmic tensor

For the leading power-law metric introduce \(A=p-Q\), \(B=p-1\), \(C=Q+p^2-2p\). Use inverse-metric variation \(E_f=(1/\sqrt{-g})\,\delta\int\sqrt{-g}f/\delta g^{ab}\) and curvature convention \(R_{00}=A/t^2\) at unit lapse. Inserting lapse \(N(t)\) with unchanged spatial powers gives orthonormal Ricci components
\[
 R_{\hat0\hat0}=\frac A{N^2t^2}+\frac{pN'}{N^3t},\qquad
 R_{\hat i\hat i}=\frac{B p_i}{N^2t^2}-\frac{p_iN'}{N^3t},\qquad
 R=\frac C{N^2t^2}-\frac{2pN'}{N^3t}.
\]
For \(N=1+n\), the first curvature action variations after removing the common spatial factor \(L_0\) are
\[
 \delta\mathcal L_{R^2}=-3C^2 t^{p-4}n-4pC\,t^{p-3}n',\qquad
 \delta\mathcal L_{\mathrm{Ric}^2}=-3(A^2+B^2Q)t^{p-4}n+
          2(pA-BQ)t^{p-3}n'.
\]
The relation \(\delta g^{00}=2n\) and integration by parts give
\[
 t^4 E_{R^2,00}=-3C^2/2+2pC(p-3),\qquad
 t^4 E_{\mathrm{Ric}^2,00}=-3(A^2+B^2Q)/2-(pA-BQ)(p-3).
\]
Define \(E=E_{R^2}/120+E_{\mathrm{Ric}^2}/60\). Up to the common factor \(\hbar/(8\pi^2)\), its coefficient is the logarithmic tensor from the Hadamard mass-scale change. Using \(\Box R=2C(p-3)t^{-4}\) gives
\[
 240t^4 E_{00}=p^2(p^2-12p+18)+(6-4p)Q-9Q^2=:F(p,Q),\qquad
 t^4\operatorname{tr}E=C(p-3)/6.
\]
Differentiating one logarithmic scale factor as in the charged calculation gives
\[
 t^4(E_{\hat i\hat i}-E_{\hat j\hat j})
 =\frac{(p-3)(3Q+p^2-2p-2)(p_i-p_j)}{60}.
\]
For example, the spatial variation of \(R^2\) follows from \(\delta R=2f''+2(\Theta+H_i)f'\) at \(\Theta=p/t,H_i=p_i/t\), and the difference of spatial Ricci actions can be obtained directly from \(\delta R_{\hat j\hat j}=\mathbf1_{i=j}(f''+\Theta f')+H_j f'\) and \(\delta R_{00}=-f''-2H_i f'\). The smooth factored corrections change each displayed coefficient only by \(O(t^\nu)\).

## Scaled mode estimates

Let \(\ell_i=1-p_i\), \(q^2=t^2\Omega^2\) and \(\Omega^2=\sum_i k_i^2/a_i^2+\mu^2\). Use \(U=\sqrt{L_0}\,\chi\) for unit coordinate volume and time variable \(s=\log t\). With \(Z=(V/(L_0t))^{1/2}U\) and \(b=t\dot V/V-1\), the mode equation takes the form
\[
 Z_{ss}+[q^2-b_s/2-b^2/4]Z=0 .
\]
It has unit current in \(s\). Near the endpoint \(q_s/q\) is bounded below by \(\min_i\ell_i/2>0\), and all fixed-order logarithmic derivatives of the coefficients are bounded. The effective frequency is positive and comparable to \(q\) in the high-frequency region. On a fixed regular region these estimates can be replaced by the usual uniform relative derivative bounds and comparison with \(|k|\). The fourth-order WKB construction from the charged calculation therefore compares the actual static-past Hadamard preparation with any regular scaled static-past preparation on the window, in normalized coefficients with error \(O(P^{-5})\) for \(P=|(\varepsilon^{\ell_i}k_i/a_{i,0})_i|\gg1\). The integral of the WKB residual from the window to the fixed slice is \(O(P^{-5})\) by the monotone frequency bound near zero. In static proper time the logarithmic-time effective frequency is \(\sqrt{q^2-1/4}\), whereas the exact static mode has WKB phase frequency \(q\). Since \(R_q=(q^{-1/2})_{ss}/q^{-1/2}=1/4\) there, the second-order phase frequency is \(q+O(q^{-3})\) and the fourth-order frequency is \(q+O(q^{-5})\), with the same bounds under fixed \(s\) derivatives. This gives normalized coefficient discrepancy \(O(q^{-6})\) on the static slice. The volume normalization multiplies both states by the same regular scaled factor, so the comparison of any orthonormal stress component has integrable error \(O(P^{-4})\) per scaled mode. The auxiliary fixed-scale renormalized diagonal is bounded by the same parameter-localization and periodization argument as in the charged calculation. The scaled spatial volume of the torus is \(L_0\varepsilon^{p-3}\).

For the small-momentum region use the physical energy \(\mathcal E=|\dot U|^2+\Omega^2|U|^2\). Its derivative is
\[
 \mathcal E'=-2\Theta|\dot U|^2+(\Omega^2)'|U|^2
          \ge -(2p+C_1t^\nu)\mathcal E/t .
\]
The bound uses \(p>p_i\) for every \(i\). For a mode with high physical wave number define the matching scale \(h\) by \(\sum_i (k_i/a_{i,0})^2h^{2\ell_i}=1\). The outer WKB bound gives bounded canonical log-time data at \(q\) equal to a fixed large constant. Transfer to \(t=h\) stays on a bounded interval in \(\log(t/h)\), since \(\ell_i>0\). This gives \(\mathcal E(h)\le C_2 h^{-p-1}\). The differential inequality yields
\[
 \mathcal E(t)\le C_3 t^{-2p}h^{p-1},\qquad 0<t\le h.
\]
Finitely many modes whose scales fall outside the near-endpoint interval satisfy the same \(O(t^{-2p})\) bound individually, including a possible homogeneous mode.

For \(t=\varepsilon\sigma\) with \(\sigma\) in a fixed positive window, the normalized modes in scaled coordinates are \(\varepsilon^{(p-1)/2}U\) divided by the square root of the scaled coordinate volume. Their per-mode energy is bounded by \(C_4(h/\varepsilon)^{p-1}\) in the region \(h\gtrsim\varepsilon\), allowing bounded transfer at the endpoints of this comparison. The scaled anisotropic radius \(\rho=\varepsilon/h\) of a nonzero momentum vector satisfies \(\sum_i(\varepsilon^{\ell_i}k_i/a_{i,0})^2\rho^{-2\ell_i}=1\). For \(\rho\gtrsim \varepsilon\), rectangular cell counting bounds the normalized count below \(\rho\) by \(C_5 \rho^{3-p}\). A dyadic shell of this radius thus contributes at most \(C_6\rho^{4-2p}\) to the scaled mean. Smooth two-point differences in any fixed Hadamard state contribute \(O(t^{-2p})\) to the physical energy and pressures by the physical energy inequality applied to the polynomially weighted fixed data modes. Their jointly Schwartz double Fourier coefficients allow taking the diagonal even for inhomogeneous states.

## The range \(0<p<2\)

The scaled infrared energy comparison is summable and tends to zero uniformly as its radius shrinks. The ultraviolet comparison and the auxiliary local expectation prove that the physical stress has logarithmic coefficient \((\hbar/8\pi^2)\,t^4 E\) multiplying \(t^{-4}\log(1/t)\), with \(O(t^{-4})\) remainder. The classical sources and fixed local curvature terms are \(O(t^{-4})\).

For \(p\le1\) the admissible \(Q\) interval is \([p^2/3,p^2)\), and for \(1<p<2\) it is \([p^2/3,1+(p-1)^2)\). The upper endpoints follow by concentration of the powers subject to \(p_i\le1\); interpolation from the equal triple realizes every intermediate value. At the lower endpoint \(F=20p^2(1-2p/3)\). At the upper endpoints the values are \(-8p^2(p-1)(p+3)\) and \(-4(p-1)^2[7+3(p-1)+2(p-1)^2]\), respectively. Concavity in \(Q\) gives strict positivity for \(0<p\le1\), and strict decrease in \(Q\) for \(1<p<2\) on the admissible interval. There is a unique energy-zero curve for \(1<p<3/2\), a single energy zero at the isotropic \(p=3/2\), and strict negativity for \(3/2<p<2\). On the curve \(1<p<3/2\),
\[
 F(p,2p-p^2)=4p(p-1)^2(3-2p)>0 .
\]
Since \(F\) is strictly decreasing for \(Q\ge p^2/3\) and \(2p-p^2\ge p^2/3\) there, a zero has \(C>0\). Its trace coefficient is nonzero. Thus throughout \(0<p<2\), the logarithmic stress already contradicts the fixed-coupling equations except at the equal powers \(p_i=1/2\).

### The isotropic radiation powers

At \(p_i=1/2\) the limiting rescaled continuum geometry is \(a(\sigma)=\sqrt{\sigma}\), with conformal time \(\eta=2\sqrt{\sigma}\) and \(a''(\eta)=0\). The positive-frequency rescaled scalar modes approach \(e^{-2iP\sqrt{\sigma}}/\sqrt{2P\sigma}\) up to per-mode constant phase. In fact in logarithmic time the outer WKB residual is uniformly integrable past any large fixed scaled frequency. Its tail integral tends to zero as that frequency grows. On a compact positive time interval the exact rescaled coefficients converge to the limiting ones. Matching at large fixed scaled frequency, then letting it grow, therefore selects the displayed normalized mode, which is the conformal Minkowski vacuum mode. This comparison is uniform on compact momentum annuli.

The scaled Wick square converges with two scaled time derivatives on a positive window to the Wick square of that vacuum. For the low-frequency region the physical bound gives \(|U(t)|\le C h^{(p-1)/2}t^{1-p}\) by integrating the first derivative, using \(p=3/2>1\). Its two scaled derivatives on a positive window obey the same squared-amplitude bound \(C\rho^{1-p}\) as the scaled energy, by the mode equation and bounded scaled momentum. The scaled lattice power \(3-p\) again gives an integrable infrared contribution. For large \(P\), the fourth-order coefficient error bounds the difference of the rescaled mode squares after \(j\le2\) derivatives by \(O(P^{j-6})\). The auxiliary smooth-parametrix and growing-torus arguments apply to the same time derivatives. These estimates justify dominated passage to the selected limiting mode after subtracting its auxiliary reference. The Wick-square change from the scale \(M\) to \(\varepsilon M\) on the rescaled geometry is \(O((\varepsilon^\nu+\varepsilon^2)|\log\varepsilon|)\) in \(C^2\), because the limiting scalar curvature vanishes. Smooth state differences give a scaled \(C^2\) bound \(O(\varepsilon^{4-2p})\) by the physical mode estimate and its once-integrated amplitude bound. One can apply this argument to spatial averages, which commute with the scalar wave operator for a spatially constant volume density.

The limiting Wick square is zero. Indeed the massless minimally coupled and conformally coupled equations coincide when \(R=0\), and the conformal transport of the Minkowski vacuum changes the geometric Wick-square prescription by a multiple of the scalar curvatures, which both vanish here. The trace formula for the minimally coupled field is \(-\mu^2\langle\phi^2\rangle-\frac12\Box\langle\phi^2\rangle\) plus its local curvature term. The first two terms are \(o(t^{-4})\) by rescaled \(C^2\) convergence. The scaled limit of \(t^4(R_{abcd}R^{abcd}-R_{ab}R^{ab})\) is \(3/4\), from \(R_{abcd}R^{abcd}\sim3/(2t^4)\) and \(R_{ab}R^{ab}\sim3/(4t^4)\). The curvature term therefore gives trace \(\hbar t^{-4}/(3840\pi^2)+o(t^{-4})\). Finite curvature-squared traces are proportional to \(\Box R=O(t^{-4+\nu})\), and the other classical and geometric traces are smaller. This excludes the equal powers \(1/2\) as well. [Conformal Wick square, Lemma 2.5](https://arxiv.org/abs/0806.0803) · [Hadamard trace, equations (80), (108)–(111)](https://arxiv.org/html/gr-qc/0512118)

## The marginal sum \(p=2\)

The physical energy bound is marginally summable. The anisotropic pressure differences have an additional small-frequency factor. For \(t\le h\), the integrated derivative estimate gives \(|U(t)|\le C h^{1/2}/t\). Hence \(t^4 |k_i/a_i|^2|U|^2\le C h(t/h)^{2\ell_i}\). The shell estimates at \(p=2\) give a bounded scaled sum for this directional gradient contribution, including the finitely many modes outside the near-endpoint matching interval. The ultraviolet pressure comparison and auxiliary estimates already bound the high-frequency remainder, and fixed state differences are \(O(t^{-4})\). Thus the log coefficient for a pressure difference comes entirely from the geometric tensor. At \(p=2\) it is proportional to \(-(3Q-2)(p_i-p_j)/60\), and \(Q\ge4/3\). If two powers differ, the spatial difference equation has a nonzero logarithmic term and cannot hold.

For \(p_i=2/3\), write \(h=|k_i/a_{i,0}|_2^{-3}\) and \(u_h(z)=h^{1/2}U(hz)\), \(v_h(z)=V(hz)/(L_0h^2)\). Uniform WKB matching at a fixed large \(z\), followed by transfer on compact intervals, gives the unit-current limiting oscillator
\[
 u''+2u'/z+z^{-4/3}u=0,\qquad
 u(z)=\frac{\sqrt{3\pi}}{2}z^{-1/2}H_{3/2}^{(2)}(3z^{1/3}).
\]
In the small-\(z\) region \(|u_h(z)|\le C/z\) and \(|(v_hu_h')'|\le C z^{-1/3}\). The limits \(b_h=\lim_{z\downarrow0}v_hu_h'\) therefore satisfy \(|b_h|^2\to1/18\) uniformly in direction as \(h\downarrow0\). The value \(1/18\) follows by inserting the half-integer Hankel form. It also follows from the conformal oscillator \((1-i/(k\eta))e^{-ik\eta}/\sqrt{2k}\) after division by \(a=\eta^2/9\) and normalization at \(k=1\). [Half-integer Hankel formulas](https://dlmf.nist.gov/10.49)

Each retained infrared mode contributes \(h(1+O(t^\nu))|b_h|^2+O(h(t/h)^{2/3})\) to \(t^4\) times its energy before the factor \(\hbar/2\). The shell errors are bounded. The lattice sum of \(h\) up to \(|k_i/a_{i,0}|_2\le t^{-1/3}\) is \((L_0/(6\pi^2))\log(1/t)+O(1)\), by the Euclidean radial integral and cell comparison. Dividing by the coordinate normalization \(L_0\) gives an infrared coefficient \(+\hbar/(216\pi^2)\). Uniform convergence of \(|b_h|^2\) suffices on all but a bounded set of physical modes, giving \(o(\log(1/t))\) in this logarithmic sum. The local mass-scale coefficient is \(-\hbar/(72\pi^2)\) from \(F(2,4/3)\). Thus the total energy has coefficient \(-\hbar/(108\pi^2)\) multiplying \(t^{-4}\log(1/t)\) and also contradicts the constraint. Smooth metric factors and arbitrary fixed Hadamard state changes preserve it.

## The range \(2<p<3\)

In this range the infrared sum is controlled by the fixed modes. For each nonzero Fourier mode, \(P_{\rm end}=\lim_{t\downarrow0}V\dot\chi\) exists. The integrated physical bound gives \(\chi=O(t^{1-p})\), and \(\partial_t(V\dot\chi)=-V\Omega^2\chi=O(t^{1-2\max_i p_i})\) is integrable. The endpoint momentum is a nonzero real functional on the mode Cauchy space. One solution tends to one, obtained by twice integrating the ordinary equation with zero endpoint momentum. The kernel of this Volterra equation has integrated bound \(O(t^{2-2\max_i p_i})\), so the solution exists by contraction on a small interval. A second solution is obtained from it by reduction of order using \(\int dt/(V\chi^2)\), and has endpoint momentum one. The zero mode obeys the same endpoint statements with its mass term. The endpoint functional has strictly positive quantum variance in every fixed Hadamard state, since its canonical conjugate has finite variance and a nonzero commutator.

The mode count with \(1/h\le R\) is \(O(R^{3-p})\), so \(\sum h^{p-1}\) over high physical modes is finite when \(p>2\). The unscaled bound \(t^{2p}\mathcal E(t)\le C h^{p-1}\) now permits dominated discrete passage to the endpoint for the entire low-frequency portion of the static-past reference. Gradients vanish in each fixed-mode limit because \(p_i<1\). The scaled ultraviolet comparison and reference mean contribute only \(O(t^{2p-4}(1+|\log t|))\) after multiplication by \(t^{2p}\). A different fixed Hadamard state changes the sum by its rapidly decaying double Fourier difference. Spatial averaging uses diagonal real-mode covariances, so the limiting coefficient is the positive sum of endpoint momentum second moments divided by \(2L_0^2\). The next-order geometric and radiation contributions vanish on this scale. A nonzero classical stiff charge contributes an additional nonnegative second moment at the same order. Thus the averaged constraint cannot hold for \(2<p<3\).

Together these cases exclude fixed-coupling semiclassical endpoints throughout the stated differentiable diagonal class. Powers outside \(0<p_i<1\), different asymptotic forms and additional sources require separate estimates.

## Replay

The companion verifies the immutable neighboring source, exact rational curvature identities and three evaluations of the marginal Hankel mode. [Charged scalar scaling proof](https://github.com/the-omega-institute/trureturing-experiments/blob/c2f8eadb7ec7a25b75ac070a753f16ba0343d045/experiments/quantum-geometry/radiation-charged-hadamard-mean-scaling/README.md)

~~~sh
python3 -B ch39-radiation-diagonal-power-law-obstruction.py
~~~
