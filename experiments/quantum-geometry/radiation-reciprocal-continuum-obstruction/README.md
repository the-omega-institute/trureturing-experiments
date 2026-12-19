# Ultraviolet escape of the reciprocal areal Hamiltonian in the longitudinal Fock space

For the exact homogeneous material-area Hamiltonian, the reciprocal coherent quantization has compact resolvent on each finite nonconstant Fourier space. On increasing longitudinal Fourier cutoffs at fixed positive Planck parameter, the reciprocal operators nevertheless tend strongly to zero in each of the two natural reference polarizations. If the mean logarithmic trace is fixed, the entire spectrum of the reciprocal Hamiltonian escapes to infinity. A block of high frequencies gives an exponential estimate in the square root of the cutoff. This follows from the configuration term alone and applies independently of the nonlinear radiation momentum term.

## The exact configuration bound

Fix an expanding reference reading with positive scale factor and conformal Hubble rate. Use the logarithmic canonical coordinates `q=log(R/R_*)` and `P=Ru`, where the positive constant R_* is chosen to equal the background trace magnitude at this reading. Thus at the reference q=0 and P=0. Use normalized circle measure dμ=dx/(2π) and real modes e_k=cos(kx)/√π, k≥1, normalized in the coordinate L²(dx) pairing. The exact energy H_N on a finite common profile space has H_N≥C∫e^q dμ with C>0 independent of the cutoff. Let b_N=(1+H_N)^(-1). If q̄ is the mean of q and q_k=∫q e_k dx, Jensen applied to the probability densities 1±cos(kx) gives

\[
\int e^q\,d\mu\ge\tfrac12
      \exp(\bar q+|q_k|/(2\sqrt\pi)).
\]

Indeed the integrals against these densities are at most twice the original integral. Their logarithmic lower bounds are respectively the mean ±q_k/(2√π). Consequently for any nonempty block I of available cosine modes, and a=1/(2√π),

\[
 b_N\le \min\{1,\; 2C^{-1}\exp(-\bar q-a\max_{k\in I}|q_k|)\}.       \tag{1}
\]

This estimate is uniform in the omitted coordinates of that phase point. The sine modes can be used in the same way but are unnecessary.

[Exact reciprocal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

## Coherent quadrature marginals

For a normalized real canonical oscillator pair (Q_k,P_k^o) and fixed ℏ>0, the coherent resolution has covariance ℏ/2 in each phase coordinate in its convolution with the sharp quadrature law. More explicitly, for commuting quadratures X_k=L_k·(Q_k,P_k^o) in distinct modes, the characteristic function of their joint coherent reading is

\[
  \operatorname{Tr}\left(\rho e^{i\sum_k\xi_k\hat X_k}\right)
      \exp\left(-\tfrac\hbar4\sum_k\xi_k^2|L_k|^2\right).
\]

This follows by integrating the displacement-covariant Gaussian oscillator resolution on a single mode, then taking tensor products of the operator characteristic functions. The expectation against ρ may include arbitrary correlations between modes. Hence the joint coherent law is the convolution of the joint sharp probability measure with independent real Gaussian noises of variances σ_k²=ℏ|L_k|²/2. In particular for intervals [-r,r], the conditional probability given any sharp outcome is bounded by the product of the centered Gaussian interval probabilities. The centered Gaussian maximizes the mass of such an interval among its translates. This can be checked by differentiating the translated integral on the positive half-line. Averaging over the sharp outcome preserves the bound.

For the sound polarization set ω_k=k/√3 and C_*²=−ℋ W_0>0, where W_0 is the negative background momentum and ℋ the reference conformal Hubble rate. The canonical transfer of the homogeneous areal quadratic gives w/W_0=(3P_c/2−2ℋ q_c)/C_*. At the background this is exactly the linear differential of the logarithmic coordinate q. Use this linear symplectic identification to select the coherent metric on the full nonlinear coefficient chart. For Q_k=√ω_k q_c and P_k^o=P_c/√ω_k its noise variance is therefore

\[
        \sigma_{k,s}^2
         =\frac{\hbar}{2C_*^2}
            \left(\tfrac94\omega_k+4\mathcal H^2/\omega_k\right).
\]

There is a fixed positive d with σ_{k,s}≥d√k. The frozen areal polarization also has this property. With X=k²/(6ℋ²), A_f=−ℋ(1+X)/W_0, B_f=ℋ(1+3X), Ω_f=ℋ√(1+5X), the frozen canonical coordinates satisfy w=(p_f−B_f q_f)/√(2A_f). Normalizing them by Ω_f yields

\[
       \sigma_{k,f}^2=
         \frac{\hbar}{4A_f W_0^2}
                 (\Omega_f+B_f^2/\Omega_f).
\]

This is asymptotic to a strictly positive constant times k. Lowering d if necessary yields a bound for both polarizations on all positive integer k at the fixed reading. Although the infinite sound and frozen representations are inequivalent, each has its own consistent finite-mode oscillator embeddings and the same noise-growth estimate.

[Homogeneous areal quadratic and reference polarizations](https://github.com/the-omega-institute/trureturing-experiments/blob/c3c784e323799136bf3ef15ded4ee5a74250caff/experiments/quantum-geometry/radiation-homogeneous-areal-quadratic/README.md)

## Uniform escape for fixed mean trace

Use a truncation containing modes 1 through N, with the same prescribed mean q̄ at every N. Fix a block I_N of cosines from ceil(N/2) to N, and choose r=δ√N for any δ>0. Since σ_k≥d√(N/2), the maximum probability for each Gaussian to lie in an interval of radius r is at most a constant θ<1 independent of the cutoff. Therefore for the coherent law of any unit vector, including entangled states,

\[
 \mathbb P_{\rho,N}\big(\max_{k\in I_N}|q_k|\le\delta\sqrt N\big)
     \le \theta^{|I_N|}.
\]

Split the expectation of the bounded positive symbol (1) using this event. With B_N the coherent operator of b_N,

\[
 \|B_N\|\le\theta^{|I_N|}
          +2C^{-1} e^{-\bar q}e^{-a\delta\sqrt N}.                \tag{2}
\]

The norm tends to zero. In fact the spectral lower bound for K_N=B_N^{-1}−1 grows at least as c exp(c'√N) for positive constants at fixed reference reading and ℏ. Formula (2) holds uniformly in normalized vectors. It does not require a particular excitation level, the vacuum, or a tensor-product input.

## Dynamic mean trace

If the constant mode is included and quantized, its coherent quadrature is an additional oscillator coordinate with a fixed mode metric independent of N. Use each polarization's corresponding Fock embedding by attaching vacuum modes past the cutoff, and extend B_N by the identity on the extra tensor factor. Let ψ be a fixed unit vector in the dense union of finite-mode subspaces with vacuum tails. For every R>0, decompose its coherent probability on the mean-coordinate event q̄≥−R and its complement. The latter probability depends only on the fixed mean-mode state, by the full resolution of identity in the other modes. In particular this probability is independent of N and tends to zero as R→∞. By (1),

\[
 \langle\psi,B_N\psi\rangle
 \le \mathbb P_\psi(\bar q<-R)
          +\theta^{|I_N|}+2C^{-1} e^{R-a\delta\sqrt N}.
\]

First let N→∞ at fixed R, then let R→∞. Since 0≤B_N≤1, the squared norm of B_Nψ is bounded by this expectation. Boundedness and density extend strong convergence B_N→0 to the full Fock space. In particular for every finite E≥0 the spectral projection of K_N on [0,E] tends strongly to zero, since it is bounded above in positive form order by (1+E)B_N. Each complex resolvent (K_N−z)^(-1), Im z≠0, also converges strongly to zero. To see this, on the range of the spectral measure of B_N it is the bounded function x/(1−(1+z)x), whose modulus is bounded by a constant times x for x∈[0,1].

The escape therefore persists even in the presence of the dynamically quantized zero mode. The conclusion assumes an increasing unrenormalized family of symbols, fixed positive ℏ, and cutoff-independent reference polarizations. It identifies an obstruction to constructing a nontrivial continuum quantum Hamiltonian by taking this family directly. A cutoff-dependent geometric renormalization would require a separate classical and quantum analysis.

## Replay

The companion script checks the pinned inputs, the two polarization variance formulas and their positive frequency growth, the finite-block Gaussian maximum bound, and a family of explicit Jensen fixtures with unresolved Fourier modes. Run it with Python 3 and the standard library.

~~~sh
python3 -B ch39-radiation-reciprocal-continuum-obstruction.py
~~~
