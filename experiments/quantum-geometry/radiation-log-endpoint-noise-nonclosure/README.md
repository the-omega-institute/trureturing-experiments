# Identical stress means and distinct noise on the logarithmic FLRW endpoint

Fix the compact flat FLRW metric with
\[
 a(t)=a_0t^{1/2}[\log(t_0/t)]^\gamma e^{f(1/\log(t_0/t))}A(t^\nu)
\]
from the endpoint-momentum calculation. Take a minimally coupled free real scalar with fixed mass. On this geometry there are fixed Hadamard states with identical one- and two-point functions and equal renormalized stress means everywhere. Their smeared stress variances can differ by any prescribed positive multiple of the squared classical energy of a fixed smooth mode. This identity holds before any endpoint limit.

## Exact variance comparison

Let \(\omega_0\) be a centered homogeneous quasifree Hadamard state. Choose a real smooth Klein–Gordon solution \(u\) from a single Fourier mode and displace the field by \(X u\), where \(X\) is a real parameter. Form a finite mixture \(\omega_\nu\) of the displaced states, with amplitude law \(\nu\). Take \(\nu\) symmetric and let \(v=\int X^2\,d\nu(X)>0\). The original Hadamard singularity is unchanged because the displacement fields are smooth. The mixture has vanishing one-point function and two-point function \(\omega_{0,2}(x,x')+v u(x)u(x')\). Thus two such amplitude laws with the same \(v\) give the same one- and two-point functions.

Let \(Y_F\) be the stress smeared with a real smooth compactly supported symmetric contravariant test tensor \(F\), in one fixed locally covariant prescription. Put \(c_F=\int F^{ab}T_{ab}[u]\,d\mathrm{vol}\), where \(T[u]\) is the classical minimally coupled stress. The coherent translation acts on the Wick observable by
\[
            Y_F\longmapsto Y_F+X Z_F+X^2 c_F\,1,
\]
where \(Z_F\) is the field smeared with the linear cross term of the polarized stress. The identity follows by substituting the smooth shift in the point-split stress, whose local geometric terms are scalar. The smeared Wick observables and the linear cross term have finite second moments in the quasifree Hadamard state. These statements can be read as identities of moments on the algebra of smeared Wick polynomials. [Wick-polynomial construction](https://arxiv.org/abs/gr-qc/9510056)

Since \(\omega_0(Z_F)=0\), the conditional mean is \(\omega_0(Y_F)+X^2 c_F\). The conditional variance in a displaced state is
\[
 \operatorname{Var}_0(Y_F)+2X\,\operatorname{Cov}_0^{\rm sym}(Y_F,Z_F)
                                  +X^2\operatorname{Var}_0(Z_F) .
\]
Averaging and including the variance of the conditional mean yields
\[
 \operatorname{Var}_{\omega_\nu}(Y_F)=
   \operatorname{Var}_0(Y_F)+v\operatorname{Var}_0(Z_F)
                       + \big(\mathbb E_\nu X^4-v^2\big)c_F^2.
 \tag{1}
\]
The same calculation for two test tensors gives a symmetric connected covariance difference \((\mathbb E_{\nu_2} X^4-\mathbb E_{\nu_1} X^4)c_Fc_{F'}\). For two distributions with matching \(v\), all contributions involving the background Wick observables and their cross terms cancel in the difference. This is a smooth rank-one change of the noise kernel, given by the product of two classical stresses. [Stress noise kernel](https://arxiv.org/abs/gr-qc/0010019)

For an explicit pair use \(X=\pm\sqrt v\) with equal probabilities in the first law. For the second, assign probability \(1-\theta\) to zero and \(\theta/2\) to \(\pm\sqrt{v/\theta}\), with \(0<\theta\le1\). Their second moments agree, and their fourth-moment difference is \(v^2(\theta^{-1}-1)\). Hence (1) gives every nonnegative value of the coefficient at fixed equal two-point function. Each state in this comparison uses finitely many coherent displacements of finite amplitude. Equality of the stress means holds for all tests on the whole regular region. The states provide identical sources for the semiclassical mean equation and different fluctuation inputs for a formulation that also uses the noise kernel.

## Endpoint coefficient for a shrinking energy window

Choose a real smooth \(u\) with nonzero affine endpoint momentum \(B=\lim_{t\downarrow0}a^3\dot u\). Such a solution is provided by the real endpoint Cauchy map. On the unit-coordinate-volume torus use the energy window
\[
 Y_\varepsilon=\int_0^\infty g(\sigma)
       \int_{\mathbb T^3} T_{\hat0\hat0}(\varepsilon\sigma,x)\,d^3x\,d\sigma,
 \qquad g\in C_c^\infty((0,\infty)),\quad g\ge0,\quad \int g=1 .
\]
For every positive \(\varepsilon\) this is a genuine spacetime smearing, with tensor coefficient \(F^{tt}=g(t/\varepsilon)/(\varepsilon a(t)^3)\) in proper time. The finite smooth-mode endpoint estimate gives
\[
 \lim_{\varepsilon\downarrow0}\varepsilon^3 L_\varepsilon^{6\gamma}
                 c_\varepsilon
   =\frac{\int_{\mathbb T^3} B(x)^2\,d^3x}{2a_0^6}
                        \int g(\sigma)\sigma^{-3}\,d\sigma
   =: C_g>0 .
\]
Indeed \(c_\varepsilon\) is the same window average for the classical solution. Its energy has leading term \(B^2/(2a^6)\) uniformly in space and throughout each compact scaled window. The gradient term is lower order by the affine field estimate. The logarithmic and smooth profile factors satisfy \(L_{\varepsilon\sigma}/L_\varepsilon\to1\) uniformly there.

The scaled variance difference has the exact nonzero limit
\[
 \lim_{\varepsilon\downarrow0}
   \varepsilon^6 L_\varepsilon^{12\gamma}
   \big[\operatorname{Var}_{\omega_{\nu_2}}(Y_\varepsilon)
          -\operatorname{Var}_{\omega_{\nu_1}}(Y_\varepsilon)\big]
     = v^2(\theta^{-1}-1)C_g^2 .
\]
The formula compares two variances on the same prescribed metric. It does not require a limit for the separate vacuum variances, and it specifies the state information needed for the difference beyond the common two-point function.

## Replay

The companion checks the pinned momentum calculation and compares twelve displacement moment fixtures in exact arithmetic. [Endpoint momentum stress](https://github.com/the-omega-institute/trureturing-experiments/blob/6d547641b8907c72868862c49463426e784d6595/experiments/quantum-geometry/radiation-log-endpoint-state-momentum/README.md)

~~~sh
python3 -B ch39-radiation-log-endpoint-noise-nonclosure.py
~~~
