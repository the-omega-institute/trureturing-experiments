# Sensitivity to higher inverse-logarithm corrections at the radiation endpoint

Consider a flat compact FLRW metric at proper time \(t>0\), with
\[
 a_j(t)=a_{0,j}t^{1/2}L_t^\gamma
              \exp f_j(L_t^{-1})A_j(t^\nu),\qquad
 L_t=\log(t_0/t),\qquad j=1,2.
\]
The functions \(f_j\) are smooth at zero, their constants are absorbed in \(a_{0,j}\), and the \(A_j\) are smooth and positive at zero with \(A_j(0)=1\). Take the same \(\gamma,t_0\), fixed scalar mass, fixed Hadamard scale \(M\) and fixed finite gravitational couplings in both cases. Assume for some fixed positive integer \(m\) that
\[
 f_2(z)-f_1(z)=d z^m+O(z^{m+1}).
\]
The first change in this logarithmic profile produces a definite leading change in the renormalized tensor. Components are measured in the corresponding orthonormal comoving frame of each geometry. In any fixed Hadamard state on each of the regular regions,
\[
 \frac{t^4L_t^m}{\hbar}
 \left(\Delta\rho,\ \Delta P_i,\ \Delta T^\mu{}_\mu\right)
 \longrightarrow
 -\frac{m d}{64\pi^2}(3,5,12),\qquad \Delta=2-1 .
 \tag{1}
\]
Other components of the tensor difference are \(o(t^{-4}L_t^{-m})\). In particular, at fixed lower coefficients and couplings, two self-consistent candidates cannot first differ in a finite inverse-logarithm coefficient. The statement compares candidates with differentiable asymptotics and allows differences smaller than every inverse power of \(L_t\).

## Scaled mode comparison at fixed Hadamard scale

Write \(\zeta=L_\varepsilon^{-1}\) and \(\sigma=t/\varepsilon\). Normalize the spatial coordinates and scale factor of each rescaled metric using its own \(a_j(\varepsilon)\). This gives \(a_{j,\varepsilon}(\sigma)=a_j(\varepsilon\sigma)/a_j(\varepsilon)\) and scaled reciprocal momenta \(P=|k|\varepsilon/a_j(\varepsilon)\). On a fixed regular window the metrics differ by \(O(\zeta^{m+1})\) through all fixed derivative orders, since
\[
 \log(a_{2,\varepsilon}/a_{1,\varepsilon})
  =d\big[(L_\varepsilon-\log\sigma)^{-m}-L_\varepsilon^{-m}\big]
    +O\big(\zeta^{m+2}(1+|\log\sigma|)\big)+O(\varepsilon^\nu)
\]
there. The same bounds hold on polynomially large \(\sigma\) intervals with the smooth-factor error estimated at \(\varepsilon\sigma\). For example, the derivative estimate for the remainder follows by applying Taylor's theorem to the smooth difference \(f_2-f_1-d z^m\) and then subtracting its value at \(\zeta\).

Align conformal-time origins at \(\sigma=1\) and use each geometry's conformal equation \(v_{\eta\eta}+(P^2-\mathcal V_j)v=0\) for \(v=a_{j,\varepsilon}\chi\). Fix a positive \(\eta_a\) below the window. Up to the polynomial endpoint \(\eta_B=\zeta^{-(2m+5)}\), \(\eta\asymp\sqrt{\sigma}\), and the potential bounds are
\[
 |\mathcal V_j|\le C\zeta\,\eta^{-2},\qquad
 |\mathcal V_2-\mathcal V_1|
    \le C\zeta^{m+1}\eta^{-2}(1+|\log\eta|).
 \tag{2}
\]
To obtain these bounds, write \(a_{\eta\eta}/a=a^2(\dot H+2H^2)\) in scaled proper time. The individual Hubble quantities differ from radiation by \(O(\zeta)\) in relative units. The variation of \(a\), \(H\) and \(\dot H\) at a common \(\sigma\) has the stated extra \(\zeta^m\). Integration of \(a^{-1}\) from \(\sigma=1\) gives relative coordinate changes \(O(\zeta^{m+1}(1+|\log\eta|))\); the potential at the shifted time therefore obeys the same bound. The scaled mass is exponentially small in \(1/\zeta\) on this interval.

Use the static-past homogeneous Hadamard state on each physical geometry, and transport its data from a fixed regular preparation slice as in the leading endpoint calculation. On
\[
           \zeta^{m+1}\le P\le\zeta^{-1/10},
 \tag{3}
\]
align each state at \(\eta_B\), up to a constant phase, with the unit-current conformal plane-wave data. The normalized discrepancy there is \(O((P\eta_B)^{-2})=O(\zeta^{2m+8})\). In the logarithmic-time canonical variable, the exact conformal plane wave has phase frequency \(q_0=P\,d\eta/d\log\sigma\). The physical frequency differs by \(O(q_0^{-1})\) there. The higher-order WKB transfer back from the fixed preparation slice has integrated normalized error \(O(q_0^{-5})\) by positive frequency growth near the endpoint and bounded relative derivatives on the regular remainder. Together these give the stated plane-wave estimate.

For \(P\ge1\), propagate \(Q=(\sqrt P v,v_\eta/\sqrt P)\) in the plane-wave frame. Its transfer and inverse are bounded by \(\exp(C\zeta/P)\) on the indicated interval. By (2) the data mismatch at common \(\eta\) is \(O(\zeta^{m+1}/P+\zeta^{2m+8})\). On the observation window the conformal time maps differ by \(O(\zeta^{m+1})\). The equation bounds \(\partial_\eta Q\) there by \(C(P+\zeta/P)\), so the mismatch after returning to a common \(\sigma\) is \(O(\zeta^{m+1}(1+P)+\zeta^{2m+8})\). The Wick-square terms through two time derivatives and stress bilinears then differ by
\[
          O\big(\zeta^{m+1}(1+P^2)+\zeta^{2m+8}(1+P)\big).
 \tag{4}
\]
The quadratic forms in \(Q\) have norm \(O(P+1+P^{-1})\); their coefficients on the two windows differ by the same bound multiplied by \(O(\zeta^{m+1})\).

For \(\zeta^{m+1}\le P\le1\), make the same plane-wave comparison down to \(\eta=1/P\) whenever that time lies above the window. The transfer norm down to \(1/P\) is \(O(1)\), since the perturbation integral is bounded by \(P^{-1}\int_{1/P}^\infty C\zeta\eta^{-2}\,d\eta=C\zeta\). The resulting discrepancy is \(O(\zeta^{m+1}(1+|\log P|)+\zeta^{2m+8})\). If \(1/P\) is already below the window, the ordinary comparison over the observation interval gives this same bound. For transfer below \(1/P\), use \(u=\log\eta\), \(Y=(\sqrt P v,\sqrt P\eta v_\eta)\), and the evolution
\[
 \partial_u Y=
      \begin{pmatrix}0&1\\0&1\end{pmatrix}Y
       +\begin{pmatrix}0&0\\\eta^2(\mathcal V_j-P^2)&0\end{pmatrix}Y.
\]
The constant matrix has uniformly bounded backward transfer. The perturbation integral on \([\log\eta_a,\log(1/P)]\) is at most \(C(1+\zeta|\log P|)\). The data and comparison propagate with uniform bounds on (3), and integration of the potential difference gives \(O(\zeta^{m+1}(1+|\log P|^2)+\zeta^{2m+8})\) for the mismatch in \(Y\). On the positive window normalized variables, their scaled proper-time derivatives, and the time-map difference behave uniformly after using the mode equation. Thus each Wick-square \(C^2\) term and each stress bilinear has difference at most
\[
          C P^{-1}\big[\zeta^{m+1}(1+|\log P|^2)+\zeta^{2m+8}\big].
 \tag{5}
\]
Multiplication by the radial measure makes (5) integrable uniformly at zero. The integral of (4) up to \(\zeta^{-1/10}\) is \(O(\zeta^{m+1/2})\).

For each target subtract its own regular auxiliary Hadamard state prepared on a common static past with a positive reference mass. The local fixed-scale expectations in the two auxiliaries differ by \(O(\zeta^{m+1})\) by smooth dependence on parameters on a common causally localized window. Periodic images are bounded by arbitrarily high powers of the inverse minimum scaled spatial period, which here is exponentially small in \(1/\zeta\). The auxiliary mode differences obey (4) and (5) by the finite-slab comparisons. At \(P\le1\), use the undivided conformal data for these auxiliaries, which are bounded because the common initial mass is positive.

Below (3) the physical energy inequality and integrated field bound of the leading logarithmic calculation give per-mode majorants \(CP^{-d_1}\) for any fixed \(d_1>1\) sufficiently close to one, including two derivatives for the Wick square. The added smooth inverse-logarithm factors are bounded and have bounded logarithmic derivatives, so they preserve that proof. The scaled sums in this region are \(O(\zeta^{(m+1)(3-d_1)})=o(\zeta^m)\) for a choice such as \(d_1<3/2\); finitely many fixed modes contribute only exponentially small terms. Above (3), comparison with the corresponding local auxiliary admits arbitrarily large uniform inverse-frequency orders from the logarithmic-time WKB recurrence. A remainder \(O(P^{-N})\) with \(N>10m+3\) suffices for \(o(\zeta^m)\) after summation. The same orders are available with finitely many window derivatives. The potentials there are smooth, the estimates use only the local near-endpoint growth and the regular outer slab, and the static-past data match the WKB expansion to arbitrary order in the phase normalization.

The normalized tori can have different periods. Replace the actual modes in (3) by the exact conformal solutions launched from plane-wave data at \(\eta_B\), with the just-derived matching error. A derivative in \(P\) of these surrogates or their observation bilinears grows at most polynomially in \(\zeta^{-1}\). This follows by differentiating the finite-interval propagator and using the two transfer bounds above in its Duhamel integral. The same estimate holds for the finite-slab auxiliary modes. Each sum uses its own inverse scaled torus volume as weight, so both have continuum measure \(d^3 P/(2\pi)^3\). Each reciprocal lattice mesh is exponentially small in \(1/\zeta\), so cell comparison passes to the common continuum integral with error \(o(\zeta^m)\). The estimates for the small and large regions apply to each lattice as well. This proves that the physical pair's fixed-scale renormalized stress in scaled units differs by \(o(\zeta^m)\). In the comparison for an arbitrary pair of fixed Hadamard states, the smooth differences from their respective references are exponentially small in scaled units, by the fixed-slice energy bound and smooth two-point differences. Mixed spatial bilinears obey the same estimates and vanish in the rotationally invariant continuum. The three diagonal pressures have the same continuum limit. For the homogeneous reference, flux vanishes by inversion of the reciprocal lattice.

## Restoring the physical scale

At \(t=\varepsilon\), use the common reference scale \(M_s=t_0 M\) in the scaled metrics. Its physical-scale correction is \(+\hbar L_t E/(8\pi^2)\), with
\[
 E=E_{R^2}/120+E_{R_{ab}R^{ab}}/60=E_{R^2}/72
\]
in the fixed inverse-metric convention on flat FLRW. Massive terms are lower order. Flat FLRW is conformally flat, so the second equality follows by combining the Gauss–Bonnet and Weyl-squared variations. The relative curvature coefficients follow from the leading derivative of \(dL_t^{-m}\):
\[
 \begin{aligned}
 \Delta(tH)&=m d L_t^{-(m+1)}+O(L_t^{-(m+2)}),\\
 \Delta(t^2R)&=6m d L_t^{-(m+1)}+O(L_t^{-(m+2)}),\\
 \Delta(t^4\Box R)&=-18m d L_t^{-(m+1)}+O(L_t^{-(m+2)}).
 \end{aligned}
\]
The time component of the scalar-curvature-squared variation is \(2RR_{00}+R^2/2+6H\dot R\) and its trace is \(6\Box R\). At the radiation values \(tH=1/2\), \(t^2R_{00}=3/4\) one obtains \(\Delta(t^4 E_{R^2,00})=-27m dL_t^{-(m+1)}+O(L_t^{-(m+2)})\). Its spatial pressures follow from isotropy and the trace. The \(L_t\) in the scale correction promotes these changes by one inverse-logarithm order, yielding (1). The finite curvature couplings themselves contribute only at order \(t^{-4}L_t^{-(m+1)}\) in the difference. Classical scalar and radiation changes and the Einstein part are of lower order. Thus at fixed couplings, a first differing nonzero \(d\) contradicts the difference of the two semiclassical equations. This argument supplies uniqueness of the inverse-logarithm coefficients whenever a solution in this class exists. It leaves existence and comparison of profiles agreeing to every order open. [Hadamard scale change](https://arxiv.org/html/gr-qc/0512118)

## Existence of the asymptotic coefficients

The fixed-scale expansion to every finite order can be obtained on one family defined for all positive rescaled time. Choose a smooth strictly positive function \(g\) on \(\mathbb R\) that equals \(1-x\) for \(|x|\le1/4\) and equals one for \(|x|\ge1/2\). For a given smooth \(f\), define
\[
 a_{\mathrm{aux}}(\sigma,\zeta)
   =\sqrt{\sigma}\,g(\zeta\log\sigma)^\gamma
      \exp\big[f(\zeta/g(\zeta\log\sigma))-f(\zeta)\big].
\]
Here \(f\) can be extended smoothly to a two-sided interval at zero. On every polynomially expanding slab \(\sigma\in[\sigma_a,\zeta^{-D}]\), with \(\sigma_a>0\) and fixed \(D\), this scale agrees with the normalized logarithmic metric apart from the smooth factor \(A\). It is uniformly comparable to \(\sqrt{\sigma}\) on the full positive axis. Its conformal time \(\eta=\int_0^\sigma a_{\mathrm{aux}}^{-1}(s,\zeta)\,ds\) is uniformly comparable to \(\sqrt{\sigma}\). The normalized physical conformal origin can be aligned with this one at \(\sigma=1\).

For the massless conformal oscillator, set \(\mathcal V=a_{\mathrm{aux},\eta\eta}/a_{\mathrm{aux}}\). At fixed positive \(\eta\ge\eta_a\) the estimates are
\[
 |\mathcal V|\le C|\zeta|\eta^{-2},\qquad
 |\partial_\zeta^j\partial_\eta^k\mathcal V|
      \le C_{jk}\eta^{-2-k}(1+|\log\eta|)^{N_{jk}}.
 \tag{6}
\]
To check these estimates, each \(\zeta\) derivative on the scale factor brings polynomial factors in \(\log\sigma\). Fixed logarithmic time derivatives preserve these bounds. For the undifferentiated potential, the departure of the logarithmic growth rate from \(1/2\) is \(O(|\zeta|)\) uniformly in \(\sigma\), with the same bound under logarithmic time derivatives. Integrating \(a_{\mathrm{aux}}^{-1}\) against the polynomial log bounds gives the corresponding relative estimates for \(\eta\) and then for its inverse. Near zero the integrals of \(\sigma^{-1/2}|\log\sigma|^k\) converge for every fixed \(k\). The chain rule then gives (6).

The conformal oscillator has a unit-current positive-frequency solution selected at future infinity by the integrability of \(\mathcal V\). For \(P\le1\), use its plane-wave Volterra equation above \(\eta=1/P\). Each parameter derivative of the kernel has \(L^1\) bound \(C_j(1+|\log P|)^{N_j}\), since its norm includes \(P^{-1}\int_{1/P}^\infty \eta^{-2}(1+|\log\eta|)^N\,d\eta\). The undifferentiated evolution norm is bounded uniformly. Below \(1/P\), use the backward transfer of \(Y\) above. Iterated variation of constants for the differentiated equation gives powers of \(1+|\log P|\) and the factor \(P^{-C|\zeta|}\) from the undifferentiated transfer over this segment. Indeed the integral bounds for transfer on consecutive segments add in its exponential estimate. Thus every fixed number of parameter derivatives of the field-square terms and stress bilinears is bounded on a compact positive observation window by \(CP^{-1-2C|\zeta|}(1+|\log P|)^N\), with similar bounds for two observation-time derivatives of the field square. This is locally integrable against the three-dimensional momentum measure for sufficiently small \(|\zeta|\).

For high \(P\), use the conformal WKB recurrence starting at \(W_0=P\), with \(W_{n+1}^2=P^2-\mathcal V+R_{W_n}\) and \(R_W=(W^{-1/2})_{\eta\eta}/W^{-1/2}\). For fixed iteration count and \(P\) large enough all phases are positive. Inductively \(W_n-P\) and its parameter and time derivatives obey bounds \(O(P^{-1}\eta^{-2-k}(1+|\log\eta|)^N)\) when the number of time derivatives is \(k\). For \(n\ge1\), the difference \(W_{n+1}-W_n\) gains two inverse powers of \(P\) at each step, with integrable time decay and the same derivative control. This follows by differentiating the rational expression for \(R_W\) and using \(\inf W\ge P/2\). The phases can be based at future infinity after removing \(P\eta\), because \(W_n-P\) and all fixed parameter derivatives are integrable there. Consequently differentiating the phase contributes bounded factors of order \(P^{-1}\) on the window. Variation of constants in the conjugate WKB pair now gives remainders with arbitrary inverse powers of \(P\), after any fixed number of parameter and window derivatives, by increasing the iteration count. A regular local static-past comparison has these same local WKB symbols. Subtract its covariance before integrating. The high-frequency remainder and its derivatives are integrable, and the local Hadamard subtraction of the comparison state depends smoothly on \(\zeta\) on the fixed regular window. Thus the renormalized continuum stress of \(a_{\mathrm{aux}}\) at fixed scaled Hadamard mass and its Wick square depend smoothly on \(\zeta\). The Wick-square assertion includes two window derivatives.

For every fixed \(m\), compare the actual metric and the massless continuum surrogate using the bands (3) and the plane-wave launch at \(\eta_B\). On the polynomial interval their normalized scale and potential differences come only from \(A\) and the scaled mass, which are exponentially small in \(1/\zeta\). The middle band evolution gives \(o(\zeta^m)\) even allowing the launch error. Below and above the band the bounds for the two states separately give \(o(\zeta^m)\) after local subtraction. The smooth low-frequency surrogate bound can use any fixed power slightly greater than one. The lattice and local image estimates are identical to those in the pair comparison. Any fixed physical Hadamard state change gives an exponentially small scaled stress correction. Therefore the physical stress at fixed scaled mass has the Taylor coefficients of this surrogate through every finite order. Restoring the physical scale adds \(L_t E\) in rescaled units, whose expansion is also in inverse powers of \(L_t\) and starts at order one because the radiation scalar curvature vanishes. A different smooth cutoff \(g\) gives the same finite coefficients by this comparison.

## Recursion for the homogeneous semiclassical equations

Fix \(t_0\), the renormalization convention and the finite couplings. Write the coefficients of \(f(z)\) as \(f_m\), with the constant absorbed in \(a_0\). The leading trace equation fixes \(\gamma=-1/720\). Consider the coefficient of \(t^{-4}L_t^{-m}\) in the residual obtained by subtracting the quantum and classical terms from the gravitational side. With lower \(f_j\) fixed, compute that coefficient for the finite polynomial having \(f_m=0\). Equation (1) shows that inserting \(f_m=d\) changes the trace coefficient of the residual by \(3m\kappa\hbar d/(16\pi^2)\). All higher coefficients enter at later orders. This determines exactly one coefficient at each step. For example, for the fixed stress convention of the finite Born subtraction, \(G+\Lambda g+\alpha E_{R^2}+\beta E_{R_{ab}R^{ab}}=\kappa(T_{\rm cl}+\langle T\rangle_M)\) gives
\[
 f_1=-\gamma\left[
   \log(2\sqrt2\,t_0 M)-\frac{49}{36}
      +\frac{96\pi^2(6\alpha+2\beta)}{\kappa\hbar}\right].
\]
Allowing \(f_1\) absorbs a change of the reference time inside the leading logarithm because \(\gamma\log(L_t+f_1/\gamma)=\gamma\log L_t+f_1/L_t+O(L_t^{-2})\).

Borel's theorem gives a real smooth \(f\) with this Taylor jet at zero. For that candidate metric and the reference stress, the trace residual is \(O(t^{-4}L_t^{-N})\) for every \(N\). The diagonal pressures have equal asymptotic coefficients by rotation of the continuum surrogate. Flux and possible mixed spatial components vanish to every algebraic inverse-logarithm order by the same lattice argument as above. For the homogeneous stress and classical sources, the complete residual is conserved. Its density and mean pressure therefore satisfy the same trace–conservation identity as the stress. Integration of the trace bound gives density \(O(t^{-4}L_t^{-N})\) for every \(N\), with the integration constant contributing only \(a^{-4}\). The pressures follow from their trace and directional equality at these orders. Smooth changes of Hadamard state have lower order than every inverse logarithm. This constructs a smooth metric with a full formal asymptotic solution and determines its Taylor coefficients. Exact solvability and the remainder below all inverse-logarithm orders remain open.

## Replay

The companion checks the immutable neighboring source, the relative curvature coefficients and the first step of the recursion. The analytic estimates above establish the state comparison and the all-orders residual. [First subleading trace](https://github.com/the-omega-institute/trureturing-experiments/blob/f733b69fedfe000a84559106e7ffa9d176011084/experiments/quantum-geometry/radiation-log-endpoint-trace-correction/README.md)

~~~sh
python3 -B ch39-radiation-log-profile-response.py
~~~
