# Curvature-coupling separation by the massive radiation shear tail

Take the expanding low-curvature branch of flat FLRW on \(\mathbb R^3\), with ideal radiation, the vacuum of the massless conformal scalar, and fixed local terms as in the [conformal-sector background](../anomaly-radiation-tt-return/README.md#a-shared-semiclassical-background). In proper time \(t\) and conformal time \(\eta\),
\[
 H^2-\beta H^4=A^2/a^4,\qquad
 a(\eta)=A\eta-\frac{\beta}{6A\eta^3}+O(\eta^{-7}),\qquad A,\beta>0 .
\]
The time origin is fixed by the expansion. Work in the smooth open branch \(a^4>4\beta A^2\). Add a finite signed list of massive scalar test fields. For each \((m,\xi)\) prepare the exact future out vacuum of that curved background before a smooth compact-time TT metric pulse. Use one fixed comoving wave vector \(p\), including the homogeneous case, and a real trace-free symmetric polarization \(e\ne 0\) with \(ep=0\). For \(p\ne0\) take the spatial pulse \(2h(\eta)e\cos(p\cdot x)\), and for \(p=0\) take \(h(\eta)e\). Read the \(+p\) mode of the proper mixed stress projected along \(e\).

**On this background the added massive late stress vanishes for every such pulse exactly when the net weight at each pair \((m,\xi)\) vanishes.** In any open interval sufficiently far down the branch, a sufficiently narrow real nonnegative pulse can reveal every mass group whose coupling weights survive. In particular, opposite weights at one mass and at two unequal curvature couplings leave a leading tail for some pulses. On exact radiation \(\beta=0\), the same field pair cancels the entire TT response. This distinguishes the effect of curvature in state preparation from the direct TT forcing vertex.

## The curved out modes

The unit-Wronskian modes obey
\[
 v_{\xi,k}''+\omega_{\xi,k}^2 v_{\xi,k}=0,\qquad
 \omega_{\xi,k}^2=|k|^2+m^2a^2+(6\xi-1)a''/a .
\]
Put \(\mu=mA\) and \(L=\log(\sqrt\mu\,\eta)\). Normalize their outgoing phases by \(\theta_k=\mu\eta^2/2+|k|^2 L/(2\mu)\) at infinity. The branch quadrature and analytic inversion in \(\eta^{-4}\) give time derivative bounds for the expansion of \(a\). In particular
\[
 a''/a=-\frac{2\beta}{A^2}\eta^{-6}+O(\eta^{-10}),\qquad
 \partial_\eta^j(\omega_{\xi,k}^2-|k|^2-\mu^2\eta^2)=O(\eta^{-2-j}) .
\]
These bounds are uniform in \(k\) on a sufficiently late ray. The phase correction to the exact-radiation frequency is integrable and \(O(\eta^{-2})\) after future integration, since the frequency is bounded below by \(c\eta\). The first WKB comparison error of the normalized mode is \(O(\eta^{-2})\). The all-order comparison, with time and momentum derivatives, follows from the same outgoing sine Volterra equation as for the [glued massive modes](../radiation-glued-massive-born/README.md#uniform-high-momentum-control) and the [prescribed radiation shear](../radiation-massive-shear/README.md#retarded-variation-on-the-late-common-metric). In this use the residual estimates apply to the fixed curved tail and then to high momentum on each intervening compact time interval. Low momentum on compact intervals is controlled by ordinary smooth parameter dependence of the oscillator with nonzero Wronskian. Thus the overlap below is Schwartz in \(k\) by integration by parts in pulse time. The same high-momentum comparison gives the Hadamard out state. Here the incoming state is the exact curved out vacuum propagated through the shear.

For a separated late observation, local Wick differentiation uses the common late geometry. The TT variation kills \(\delta R\) on flat FLRW and the projection eliminates the Hessian of the Wick square and isotropic terms. The only change to the [two-mode response](../radiation-massive-shear/README.md#one-nonzero-spatial-wave-number) is to use the curved modes in all factors. With
\[
 I_{m,\xi,p}(k)=\int h(u)v_{\xi,k}(u)v_{\xi,p-k}(u)\,du,\qquad
 q(k)=k^\mathsf{T} e k ,
\]
the late first variation is \(2\hbar a^{-4}\) times the real part of the integral of \(i q(k)^2\overline{I_{m,\xi,p}(k)}v_{\xi,k} v_{\xi,p-k}\) with measure \(d^3k/(2\pi)^3\). At \(p=0\) this is the homogeneous response. For the two-mode case spatially cutting off the pulse outside a local observation's causal past justifies using the smooth family of incoming Hadamard remainders. [Hollands and Wald, Lemma 6.2](https://arxiv.org/pdf/gr-qc/0404074#page=69)

The outgoing product has the expansion
\[
 v_{\xi,k}v_{\xi,p-k}=(2ma)^{-1}e^{-i(\theta_k+\theta_{p-k})}
             +O\bigl(a^{-3}(1+|k|^4+|p-k|^4)\bigr).
\]
The frequency-amplitude error has this bound by \(ma\asymp\eta\) and the square-root subtraction, and the phase error by the uniform pure-radiation phase estimate plus the integrated curvature correction. Rapid decay of the overlap makes the resulting error in the stress \(O(a^{-7})\). Shifting momentum to \(k=p/2+\sqrt\mu\,r\) gives the same quadratic phase and quartic vertex as on exact radiation. The result is
\[
 \Pi_{m,\xi,p} =
 \frac{\hbar \mu^{7/2}\operatorname{tr}(e^2)}
      {16\pi^{3/2}m\,a^5 L^{7/2}}
 \operatorname{Re}\!\left[
  i\,\overline{I_{m,\xi,p}(p/2)}
       e^{-i(\mu\eta^2+|p|^2 L/(4\mu)+7\pi/4)}\right]
 +O(a^{-5}L^{-9/2}) .
 \tag{1}
\]
The overlap can vanish for a specified pulse. The finite-list test below chooses a common pulse with nonzero leading overlap for each surviving group.

## Separation within a fixed mass

At \(k=p/2\) set \(w_\xi(\eta)=v_{\xi,k}(\eta)^2\) and write the squared frequency as \(Q+\xi P\), with \(P=6a''/a\). The mode equation gives the exact symmetric-square equation
\[
 w_\xi'''+4(Q+\xi P)w_\xi'+2(Q'+\xi P')w_\xi=0 .
\]
At one fixed mass, combine identical couplings and let \(c_i\) be the remaining weights at distinct real \(\xi_i\). Put \(S_j=\sum_i c_i\xi_i^j w_{\xi_i}\). If \(S_j\) vanishes identically on a sufficiently late half-ray, the weighted equation gives
\[
 4P S_{j+1}'+2P'S_{j+1}=0,\qquad
 (\sqrt{|P|}\,S_{j+1})'=0 .
\]
Here \(P\ne0\) on that ray by its sign and leading term. Since \(S_{j+1}=O(\eta^{-1})\) and \(P=O(\eta^{-6})\), the constant is zero. Thus \(S_0=0\) would imply the vanishing of all moments, including the first \(n\) for a list of \(n\) couplings. The Vandermonde matrix on the distinct \(\xi_i\) then gives \(c_i w_{\xi_i}=0\) at every time on the ray. The unit Wronskian prevents a zero of \(v_{\xi_i,k}\) on it, so all \(c_i=0\).

The positive-time branch is real analytic. Each surviving group has a real-analytic \(S_0\) with isolated zeros. Choose a center in the specified late interval avoiding the finite union of the groups' zero sets. A narrow positive bump makes each overlap \(\int h S_0\) nonzero, by continuity of \(S_0\) and its nonzero value at the center. Proper time satisfies \(t=A\eta^2/2+t_c+O(\eta^{-2})\), so the phase in (1) has form \(2mt+(|p|^2/(8mA))\log t+\) constant \(+o(1)\). After scaling away the common envelope, the signed sum over mass groups has strictly positive late dyadic mean square. Cross terms with different nonzero linear frequencies have vanishing mean, from one integration by parts for \(e^{i\omega t}t^{i\alpha}\) on \([T,2T]\). Thus the late response for that pulse cannot vanish identically. Conversely identical masses and couplings with the same state have identical TT responses and cancel with zero net weight.

For two unequal couplings one can also see the separation at a fixed late pulse center. For fixed momentum and mass, the leading difference of the WKB frequencies is
\[
 W_{\xi_1}-W_{\xi_2}
 =-\frac{6\beta(\xi_1-\xi_2)}{m A^3}\eta^{-7}+O(\eta^{-9}) .
\]
The square-root term gives this coefficient directly. In the first WKB derivative corrections, the coupling difference starts at relative order \(\eta^{-12}\), since \((\omega_{\xi_1}-\omega_{\xi_2})/\omega=O(\eta^{-8})\) and the first derivative correction costs four inverse powers of \(\eta\). Higher corrections improve the power. With a common outgoing phase at infinity, integrating the frequency difference backward from infinity yields
\[
 \frac{v_{\xi_1,k}}{v_{\xi_2,k}}=1-
     i\,\frac{\beta(\xi_1-\xi_2)}{m A^3}\eta^{-6}+O(\eta^{-8}).
\]
For this estimate use a WKB trial of at least three correction orders, whose normalized Volterra error is \(o(\eta^{-8})\). The amplitude ratio differs from one at order \(\eta^{-8}\). At \(k=p/2\) the difference of squared modes is therefore nonzero at sufficiently late times, so a narrow positive pulse there gives a leading tail for the pair.

The conformal sector supplies the background solution. Existence and stability after including the massive homogeneous stress in that background remain open.

## Replay

Run `python3 ch39-anomaly-massive-tensor-coupling.py` in this directory. It checks the exact curvature from the low-curvature branch, the symmetric-square identity using independent Taylor evolution, and backward integration of a common-mass mode pair at different curvature couplings. The numerical initial data include the leading coupling-dependent outgoing phase at a far matching point. Increasing the matching scale and reducing the integration step checks sensitivity to the numerical initialization. The large-time comparison checks the leading coefficient and its relative second-power correction.
