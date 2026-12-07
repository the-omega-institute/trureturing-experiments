# Joint metric and æther Ward identity for the Gaussian matter cut

The flat scalar doublet has a positive two-particle spectral matrix for the combined metric and æther sources. Its joint Ward direction is null at every momentum. At zero spatial momentum, the raw metric momentum density and the æther current have equal, nonzero heavy–light amplitudes. A test that keeps only the metric source therefore detects a discontinuity in the temporal Ward contraction. [Classical sourced Ward identity](https://github.com/the-omega-institute/trureturing-experiments/pull/1573) · [Covariant matter action and exact fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/1563) · [Research issue #1629](https://github.com/the-omega-institute/trureturing-experiments/issues/1629)

## Vary the independent sources

Use signature \((-+++)\), let \(w=u/\sqrt{-g(u,u)}\), and take the action
\[
 S[\phi;g,u]=\tfrac12\int d^4x\sqrt{-g}
 \left[(-g^{\mu\nu}C+w^\mu w^\nu(I-C))_{ab}
        \partial_\mu\phi_a\partial_\nu\phi_b-\phi^\mathsf{T} M^2\phi\right].
\]
Here \(C,M^2\) are real symmetric positive matrices. The normalization of the independent vector source extends the unit-vector action away from \(g(u,u)=-1\). At \(g=\eta,\ u=\partial_t\), for independent variations \(h_{\mu\nu}=\delta g_{\mu\nu}\), \(v^\mu=\delta u^\mu\), one has \(\delta w^0=h_{00}/2\) and \(\delta w^i=v^i\). In the convention \(\delta S=\int(\tfrac12 T^{\mu\nu}h_{\mu\nu}+J_i v^i)\), the flat operators are
\[
\begin{split}
 T^{00}&=\dot\phi^\mathsf{T}\dot\phi-\mathcal L_0,\quad
 T^{0i}=-\dot\phi^\mathsf{T}C\partial_i\phi,\\
 T^{ij}&=\delta^{ij}\mathcal L_0+(\partial_i\phi)^\mathsf{T}C\partial_j\phi,\quad
 J_i=\dot\phi^\mathsf{T}(I-C)\partial_i\phi ,
\end{split}
\]
where \(2\mathcal L_0=\dot\phi^\mathsf{T}\dot\phi-\partial_i\phi^\mathsf{T}C\partial_i\phi-\phi^\mathsf{T}M^2\phi\). Normal-order these quadratic expressions in the flat Gaussian vacuum. A linearized diffeomorphism adds \(2\partial_{(\mu}\xi_{\nu)}\) to \(h_{\mu\nu}\) and \(-\partial_t\xi^i\) to \(v^i\). Its matter-shell conservation equations are \(\partial_\mu T^{\mu0}=0\) and \(\partial_\mu T^{\mu i}=\partial_t J_i\). In particular \(T^{0i}-J_i=-\dot\phi^\mathsf{T}\partial_i\phi\).

## Factor the two-particle Ward contractions

Take modes \((E,\mathbf p,a)\), \((F,\mathbf q,b)\), with \(a,b\) real eigenvectors of the two radial squared-frequency matrices. Write \(s=a^\mathsf{T}b,\ c=a^\mathsf{T}Cb,\ m=a^\mathsf{T}M^2b\), and
\[
 R_p=E^2s-|\mathbf p|^2c-m,\qquad
 R_q=F^2s-|\mathbf q|^2c-m,\qquad
 \Omega=E+F,\quad \mathbf K=\mathbf p+\mathbf q .
\]
Use annihilation waves \(e^{-iEt+i\mathbf p\cdot\mathbf x}\) for the vacuum-to-pair form factor and add both field assignments. With the common state normalization placed in phase space, \(\mathcal L_0\) gives \(-EFs+\mathbf p\cdot\mathbf q\,c-m\), and direct substitution yields
\[
 \Omega T^{00}-K_jT^{j0}=-F R_p-E R_q,\qquad
 \Omega (T^{0i}-J_i)-K_j T^{ji}=-q_iR_p-p_iR_q .
\]
The right sides vanish by the two eigenvalue equations, also for differing incoming momentum magnitudes. The joint spectral matrix is the integral of outer products of these form factors against positive two-body phase space. It is positive semidefinite and annihilates the joint Ward directions on each shell, before integration.

## Longitudinal response at zero spatial momentum

For a distinguishable heavy–light pair with momenta \(\mathbf p,-\mathbf p\), both modes use the same radial squared-frequency matrix. They have zero overlap and \(T^{0i}=J_i=(E_H-E_L)p_i c\). For a diagonal pair the momentum-density amplitude vanishes, since the energies agree. The Fourier convention uses \(e^{i\Omega t-i\mathbf K\cdot\mathbf x}\) for the connected Wightman function. Each distinguishable pair has measure
\[
 (2\pi)^4\delta^{(4)}(k-p-q)
 \frac{d^3p}{(2\pi)^3 2E_H}\frac{d^3q}{(2\pi)^3 2E_L},
\]
with the two field assignments already included in the amplitude. The radial Jacobian and \(\int d\hat p\,\hat p_i\hat p_j=4\pi\delta_{ij}/3\) then give
\[
 \rho_{T^{0i}T^{0j}}(\Omega,\mathbf 0)
 = \delta_{ij}\frac{r^4(E_H-E_L)^2c^2}
 {12\pi E_H E_L(E_H'+E_L')},\qquad E_H(r)+E_L(r)=\Omega.
\]
The same coefficient occurs in the mixed and æther-current entries. Under \([M^2,C]\ne0\) the branches are simple. The radial root is unique above \(E_H(0)+E_L(0)\), since \(E_\alpha'=r\,v_\alpha^\mathsf{T}Cv_\alpha/E_\alpha>0\) for \(r>0\). If \(\mathscr J\) is the invariant magnitude of the off-diagonal entry of the real skew commutator, then \((E_H-E_L)^2c^2=\mathscr J^2/\Omega^2\). The raw metric density is strictly positive above threshold and grows as \((\Omega-E_H(0)-E_L(0))^{3/2}\) there, with a positive coefficient. The joint contraction \(\Omega(T^{0i}-J_i)\) has zero spectral weight. Local changes at coincidence add polynomials to the corresponding two-vertex kernel and preserve its discontinuity. [Phase-space convention for the tensor cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1597) · [Point-supported ambiguity](https://github.com/the-omega-institute/trureturing-experiments/pull/1593)

At \(r^2=13/16\) in the direct-vertex fixture, \(E_H=2,\ E_L=1,\ c=-1/4\) and \(E_H'+E_L'=3r/4\). Hence each spatial diagonal entry above is \(r^3/(288\pi)=13\sqrt{13}/(18432\pi)\) at \(\Omega=3\). The replay checks the two source amplitudes at opposite and noncollinear momenta, then evaluates the scalar factor exactly after dividing \(\pi\rho\) by \(r\).

The result concerns the Gaussian matter spectral kernel with these source conventions. The coincident time-ordered Ward identity includes second variations of the source action, and the coupled interacting theory requires additional analysis.

~~~sh
python3 ch39-aether-joint-matter-ward.py
~~~
