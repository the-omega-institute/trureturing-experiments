# Uniform ordered covariance in the optical time of a logarithmic radiation endpoint

Consider the flat FLRW torus with
\[
 a(t)=a_0\sqrt t\,L_t^\gamma\exp f(L_t^{-1})A(t^\nu),\qquad L_t=\log(t_0/t),
\]
where \(f,A\) are smooth at zero, \(f(0)=0\), \(A(0)=1\), \(A>0\) and \(\nu>0\). Use the minimally coupled scalar of fixed mass with the static-past homogeneous Hadamard reference. Rescale proper time to \(\sigma=t/\varepsilon\) and put \(a_\varepsilon(\sigma)=a(\varepsilon\sigma)/a(\varepsilon)\). Use the actual rescaled conformal time
\[
 \eta(\sigma)=\int_0^\sigma a_\varepsilon(s)^{-1}\,ds,\qquad z=2\eta .
\]
Fix a compact interval \(I\subset(0,\infty)\) in \(z\). Write \(\zeta=L_\varepsilon^{-1}\). For every smooth nonnegative window \(g(\sigma)d\sigma\) supported in \(I\) in the optical coordinate \(z\), define
\[
 q_g(z)=\frac{g(\sigma(z))\mathcal H(z)}{2a_\varepsilon(\sigma(z))^3},
 \qquad b_g=q_g'+q_g/z,\qquad \mathcal H=\partial_\eta\log a_\varepsilon .
\]
The prime on \(q_g\) means \(d/dz\). The Hubble factor is positive on \(I\) for small \(\varepsilon\). Thus every smooth nonnegative compactly supported \(q_g\) occurs, up to positive mass rescaling. The normalized centered energy \(X_\varepsilon(g)\) and its ordered reference covariance \(K_\varepsilon(g,k)\) use the same spatial average and volume normalization as the fixed-window calculation.

The radiation kernel \(K_0(b_g,b_k)=\pi^{-2}\int_0^\infty\widehat b_g(P)\overline{\widehat b_k(P)}\,dP\) gives a uniform bound
\[
 |K_\varepsilon(g,k)-K_0(b_g,b_k)|
   \le C\zeta^{1/2}\|b_g\|_2\|b_k\|_2.
 \tag{1}
\]
The constant is independent of the window derivatives. The estimate also applies with both sides restricted to radial momenta \(P>P_*\ge1\), using the same exponent. For opposite intervals with separation \(d=d(\varepsilon)\) and fixed outer radius \(R\) inside \(I\), write \(L_d=\log(2R/d)\). Along paths \(d\downarrow0\) with \(\zeta^{1/2}L_d^2\to0\), the supremum of the finite-scale normalized imaginary covariance has deficit \(\pi^4/(2L_d^2)+o(L_d^{-2})\). The positive near-optimal family also gives the saturated ordered Gaussian limit in every fixed normal state. These conclusions include the formal semiclassical endpoint with \(\gamma=-1/720\) while treating the metric as fixed.

## Global high-frequency comparison in the optical coordinate

The conformally rescaled oscillator \(v=a_\varepsilon\chi\) obeys \(v_{\eta\eta}+(P^2-V)v=0\), with \(V=a_{\varepsilon,\eta\eta}/a_\varepsilon-\varepsilon^2\mu^2 a_\varepsilon^2\). As \(z\) runs in \(I\), the \(\sigma\) coordinate remains in a fixed compact positive interval. On that interval \(a_\varepsilon\) and its conformal derivatives agree with the radiation values up to \(O(\zeta)\) in every fixed finite derivative order. The conformal time originates at the endpoint. Its value on the compact interval agrees with \(2\sqrt\sigma\) up to \(O(\zeta)\) by integrating \(a_\varepsilon^{-1}\). For instance the near-endpoint integrand has an \(O(\zeta(1+|\log s|)^C)s^{-1/2}\) difference for \(s\) between \(e^{-1/(2\zeta)}\) and a fixed upper endpoint. The omitted integral is exponentially small, using bounded inverse-logarithm factors and the polynomial control of the logarithmic factor. The estimates give \(\mathcal H=2/z+O(\zeta)\) on \(I\).

From the window to a fixed point in the static preparation patch, the rescaled potential satisfies
\[
 \sum_{j=0}^2\|\partial_\eta^j V\|_{L^1}
       +\|V\|_\infty+\|\partial_\eta V\|_\infty\le C\zeta .
 \tag{2}
\]
For the interval \(t\le\sqrt\varepsilon\) above the observation window, \(L_t\) and \(L_\varepsilon\) are comparable. The geometric potential comes from \(a_\varepsilon^2(\dot H_\varepsilon+2H_\varepsilon^2)\), where \(H_\varepsilon=\dot a_\varepsilon/a_\varepsilon\) and a dot denotes \(d/d\sigma\). The radiation term cancels. Its \(j\)-th conformal derivative is bounded by
\[
 C_j\big(\zeta\,\sigma^{-1-j/2}
     +\varepsilon^\nu \sigma^{\nu-1-j/2}
     +\varepsilon^2 \sigma^{1-j/2}\big).
\]
Integrate against \(d\eta\le C\sigma^{-1/2}d\sigma\) up to \(\sigma=\varepsilon^{-1/2}\). The latter two integrals are exponentially small in \(L_\varepsilon\), including a logarithm in a borderline case. The sup bounds follow from the same pointwise bounds on this interval. For \(t\ge\sqrt\varepsilon\), let \(c_\varepsilon=\varepsilon/a(\varepsilon)\). The physical conformal derivatives of order \(j\) of the physical potential are \(O(t^{-1-j/2}L_t^C)\) in the endpoint region. The scaled \(L^1\) integral is \(c_\varepsilon^{j+1}\) times the physical conformal integral, yielding \(O(\varepsilon^{(j+1)/4} L_\varepsilon^C)\). The scaled sup has factor \(c_\varepsilon^{j+2}\). On the remaining fixed regular slab the physical quantities are bounded. The auxiliary static preparation uses a finite slab from a point in the static region. Its smooth connection only contributes these latter bounds.

For every \(P\ge1\), take \(W=P-V/(2P)\), with the phase \(\int Wd\eta\) based at a fixed interior point of \(I\). The positive-current mode of this frequency is \(e^{-i\int W}/\sqrt{2W}\). It has equation residual equal to its amplitude times \(P^2-V-W^2+(W^{-1/2})_{\eta\eta}/W^{-1/2}\), whose \(L^1\) norm is \(O(\zeta/P^2)\) by (2). The exact plane-wave-frame transfer for \((\sqrt P\,v,v_\eta/\sqrt P)\) is bounded by \(\exp(C\|V\|_1/P)\). At the static initial point the true frequency is \(\sqrt{P^2-V}\). Its phase-aligned normalized data differ from those of \(W\) by \(O(V^2/P^4)\). Duhamel therefore bounds the normalized data error on \(I\), up to a common phase per mode, by \(O(\zeta/P^3)\).

Use \(\widehat f(P)=\int e^{-iPz}f(z)\,dz\). In this phase convention the pair energy coefficient is
\[
 P B_\varepsilon(g;P)
   =\widehat b_g(P)
       +\widehat {\,r_g-q_g/z-Jq_g\,}(P)
       +O(\zeta P^{-1})\|q_g\|_1 ,
 \tag{3}
\]
where \(J(\eta)=\int_{\eta_*}^{\eta}V\,d\eta'\) and
\[
 r_g=\frac{g}{4a_\varepsilon^3}
               \big(\mathcal H^2+a_{\varepsilon,\eta\eta}/a_\varepsilon\big).
\]
To verify (3), the WKB pair integral has integrand
\[
 \frac{g\,e^{-2i\int Wd\eta}}{4a_\varepsilon^3 W}
    \left[\left(-iW-\mathcal H-\frac{W_\eta}{2W}\right)^2
             +P^2+\varepsilon^2\mu^2a_\varepsilon^2\right]
\]
in \(dz\). The two mass terms cancel when \(P^2-W^2\) is combined with the explicit mass term. After multiplication by \(P\), the integrated amplitude is \(iPq_g+r_g\) to the required order. The phase is \(e^{-iPz}(1+iJ/P+O(\zeta^2/P^2))\) up to a constant phase, giving \(-Jq_g\). The \(iPq_g\) term is the transform of \(q_g'\). Replacing the approximate mode by the exact one changes the pair integral multiplied by \(P\) by \(O(\zeta/P)\|q_g\|_1\), because the quadratic expression in normalized oscillator data has norm \(O(P^2)\). Finally \(r_g-q_g/z=O(\zeta)|q_g|\) on \(I\).

The equation \((zq_g)'=zb_g\) gives \(\|q_g\|_1+\|q_g\|_2\le C\|b_g\|_2\). The transform error in (3) thus has radial \(L^2(dP)\) norm \(O(\zeta)\|b_g\|_2\) above \(P=1\). The same estimate holds for the normalized lattice norm with weight \(h^3/P^2\), where \(h=2\pi\varepsilon/a(\varepsilon)\). Apply the fixed-support lattice cubature estimate to the transform term, and use \(\sum_{P\ge1}h^3 P^{-4}\le C\) for the pointwise remainder. The cubature applies to every real smooth compactly supported profile, including the correction in (3).

## Low momenta and the uniform covariance estimate

For \(\zeta\le P\le1\), compare instead with the conformal plane wave directly. The true frequency at the static initial point differs from \(P\) in relative units by \(O(\varepsilon^2 a_{\rm stat,scaled}^2/P^2)\), which is exponentially small on this band. Equation (2) bounds both the transfer and its inverse in the plane-wave frame uniformly since \(\zeta/P\le1\). It also bounds the difference from the plane wave in normalized data by \(O(\zeta/P)\), after matching the initial phase. On \(I\) the pair quadratic multiplied by \(P\) is bounded in these variables. Its plane-wave integral is \(\widehat {q_g'+\widetilde r_g}(P)\), where \(\widetilde r_g=g(\mathcal H^2+\varepsilon^2\mu^2a_\varepsilon^2)/(4a_\varepsilon^3)\). Thus
\[
 |P B_\varepsilon(g;P)-\widehat b_g(P)|\le C(\zeta/P)\|b_g\|_2
\]
after a common phase adjustment, using \(\widetilde r_g-q_g/z=O(\zeta)|q_g|\). For example, the squared radial norm of this error on the band is \(O(\zeta)\|b_g\|_2^2\), in the integral and in the lattice with weight \(h^3/P^2\). For the latter, group the points into dyadic shells between \(\zeta\) and one.

For \(P<\zeta\), the logarithmic-endpoint energy estimate bounds the unsmeared mode energy on \(I\) by \(CP^{-5/4}\), apart from individually controlled fixed low physical modes. This is the low-momentum estimate for any exponent just above one, applied on the fixed compact proper-time interval that contains \(I\). It applies to the observation sup as well as to a fixed window. The energy bound multiplied by \(\int |g|d\sigma\le C\|b_g\|_2\) controls \(|B_\varepsilon|\). On lattice shells the contribution to its squared norm with the radial lattice measure \(h^3\) is \(O(\zeta^{1/2})\|b_g\|_2^2\). The fixed low modes have unscaled energies \(O(\varepsilon^{-3}L_\varepsilon^{-6\gamma})\), giving exponentially small squared contributions after the fluctuation normalization, uniformly for \(\int |g|\le C\|b_g\|_2\). This includes the homogeneous mode in the reference. The radiation comparator has bounded \(\widehat b_g(P)\) on this band and squared radial norm \(O(\zeta)\|b_g\|_2^2\), also on the lattice.

In the lowest band the covariance discrepancy is bounded by the sum of the squared norms for diagonal terms, and by the corresponding products for cross terms. It is \(O(\zeta^{1/2})\|b_g\|_2\|b_k\|_2\). In the middle band the phase-aligned error is bounded by \(C\zeta/P\) and both amplitudes are bounded, in units of the profile norms. Hence the covariance discrepancy there is \(O(\zeta(1+|\log\zeta|))\|b_g\|_2\|b_k\|_2\) by summing on dyadic shells. Above one the radial lattice norm estimate \(O(\zeta)\) for each difference gives the same order in the covariance by Cauchy–Schwarz. The phases are shared by all windows on each mode and cancel in the covariance. The fixed-support lattice midpoint bound gives an additional \(O(h)\) error for the radiation covariance. This proves (1). Above \(P_*\ge1\) the high-frequency estimate alone suffices. In this case the norm of \(P B_\varepsilon\) on the tail is bounded by \(C(\|1_{[P_*,\infty)}\widehat b_g\|_2+(\zeta+\sqrt h)\|b_g\|_2)\) from (3) and the cutoff cubature estimate. Here the transform norm is the continuum norm on the positive frequency half-line.

## Simultaneous small gaps

Take the two admissible windows in the optical time interval \(I\). Their associated radiation profiles range over precisely the positive \(q\) pairs in the Carleman calculation. The diagonal reference covariance is \(\pi^{-1}\|b_g\|_2^2\) up to a relative \(O(\zeta^{1/2})\) error. Consequently the supremum of the normalized imaginary covariance differs from its radiation value by \(O(\zeta^{1/2})\), including when the allowed gap depends on \(\varepsilon\). The sharp Carleman rate transfers along every path specified above.

For the same paths, consider the explicit near-optimal \(q\)'s built from cutoff sine profiles and a compensating outer bump. Before mass normalization their \(b\)'s have bounded \(L^2\) norms converging to one and derivative norms \(O(d^{-1})\). Use \(P_*=\varepsilon^{-1/4}\). Since \(\log(1/d)=o(L_\varepsilon^{1/4})\), their radiation tail norms are \(O(P_*^{-1}d^{-1})\) by Plancherel. The bound on the exact tail just derived gives an \(O(P_*^{-1}d^{-1}+\zeta+\sqrt h)\) error upon dropping the tail exponents on the vacuum. The exact number coefficient satisfies \(D_\varepsilon(P)\le C(P+1)\) above one, using the normalized data estimate, and \(D_\varepsilon(P)\le CP^{-5/4}\) below one on the nonexceptional modes. The corresponding normalized number coefficient \(\mathcal L_\varepsilon^{-1/2}D_\varepsilon\) has maximum \(O(h^{3/2}(P_*+1)+h^{1/4})\) on the kept modes. A fixed exceptional physical mode, including the homogeneous mode, tends to zero exponentially in \(L_\varepsilon\) with the same normalization. The ordered oscillator expansion in pair coefficients gives a vacuum characteristic product error bounded by this maximal number estimate times the bounded total reference variance. In taking the product logarithm the additional error vanishes at least at the same order, since each quadratic scalar term is bounded by the squared normalized maximum and their sum is bounded.

All the errors are \(o(L_d^{-2})\) in vacuum, including (1), so the characteristic products can be compared to the Gaussian formula with the current radiation covariance at that precision, after standardizing. In the limit the diagonal covariances are one and the left-to-right cross covariance is \(-i\). Every fixed normal state has the same ordered limit by approximating it in trace norm by a state on a fixed bounded-occupation head tensored with the vacuum tail. Each of its fixed modes has vanishing normalized centered energy coefficient as above. Finite-head restriction for the homogeneous coordinate can use Schwartz vectors. The unitary product has operator norm one, which removes the head approximation.

## Replay

The companion checks the pinned inputs and compares (3) before window integration with an independent fourth-order time stepper for the conformal oscillator. The fixture uses a compact conformal deformation with four continuous derivatives, both signs of the deformation, and three frequencies for each magnitude. It checks the local amplitude and integrated phase correction. [Fixed-window variance](https://github.com/the-omega-institute/trureturing-experiments/blob/f89db38f6f54375d3be22911d515251ac690d82a/experiments/quantum-geometry/radiation-log-endpoint-window-variance/README.md) · [Mode comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/1caccab38a33138400243672bad1e60fc2749231/experiments/quantum-geometry/radiation-log-profile-response/README.md) · [Carleman gap rate](https://github.com/the-omega-institute/trureturing-experiments/blob/cb2559750c560b714b32870fde58f4b9f6d67dcb/experiments/quantum-geometry/radiation-window-gap-rate/README.md) · [Lattice cubature and ordered oscillator expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/063aeed4441300911cbe53b90b2bad0a77055edf/experiments/quantum-geometry/radiation-window-joint-rate/README.md)

~~~sh
python3 -B ch39-radiation-log-optical-windows.py
~~~
