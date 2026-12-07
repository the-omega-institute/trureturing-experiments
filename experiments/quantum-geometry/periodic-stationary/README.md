# The stationary-state threshold for nonzero periodic mediator modes

The linear physical Weyl algebra of the finite modified mediator on the marked flat three-torus splits into the homogeneous sector and the nonzero Fourier sector. On the nonzero sector, there is a regular state invariant under time translation exactly when the scalar stiffness is strictly positive at the smallest allowed nonzero momentum. The positive regime has a pure quasifree ground state with distributional two-point functions. At the threshold a scalar pair is free, and beyond it a scalar pair is hyperbolic. [Fixed-momentum scalar criterion](https://github.com/the-omega-institute/trureturing-experiments/pull/1681) · [Homogeneous shapes](https://github.com/the-omega-institute/trureturing-experiments/pull/1728) · [Research issue #1737](https://github.com/the-omega-institute/trureturing-experiments/issues/1737)

## The effect of the box size

Take the finite modified Einstein–æther mediator action with \(c_{13}=0\), \(\alpha=c_{14}\in(0,2)\), \(c_2>0\), \(M_P^2>0\), positive bare transverse speed \(c_A\), and finitely many real polar mediators with couplings \(\beta_j\), masses \(M_j>0\) and speeds \(c_j>0\). For metric cone support also take the bare non-tensor speeds strictly below one. Let \(K=|k|\), and write \(K_{\min}>0\) for the smallest nonzero momentum on the fixed torus. For a cubic torus of side length \(L\), \(K_{\min}=2\pi/L\). Use the physical linear algebra modulo infinitesimal periodic diffeomorphisms. Its nonzero sector is the invariant subspace of solutions with zero spatial mean, with the restricted symplectic form.

At each nonzero Fourier momentum, spatial gauge removes the longitudinal and vector metric gauge components. Scalar time gauge sets the spatial longitudinal æther potential to zero. The scalar acceleration then contains the spatial gradient of the lapse, so its matter coupling introduces no scalar velocities. The scalar shift couples to the time derivative of the scalar metric perturbation and can be eliminated separately. In a real Fourier basis the reduced scalar configuration has unit kinetic matrix and stiffness
\[
S(K)=
\begin{pmatrix}
 c_S^2 K^2 & h K\beta^{T}\\
 hK\beta & D(K)+\beta\beta^{T}
\end{pmatrix},
\qquad
D_{jj}(K)=M_j^2+c_j^2K^2,\quad
\mathcal K=\frac{2(2+3c_2)}{c_2},\quad
h=\frac{2}{\sqrt{\mathcal K\alpha}},\quad
c_S^2=\frac{h^2(2-\alpha)}2 .
\]
The relative phase of the longitudinal and scalar amplitudes fixes the displayed sign of the off-diagonal entry. The transverse acceleration term is linear in the wave velocity. In the canonical energy it replaces the wave momentum \(p_A\) by \(p_A-\beta^T X\) in its positive kinetic square. The rest of the transverse energy is the sum of the mediator kinetic squares and positive gradient and mass squares. The two tensor polarizations have positive energy and unit speed. [Scalar reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1681) · [Transverse canonical energy](https://github.com/the-omega-institute/trureturing-experiments/pull/1731)

Completing the scalar wave square leaves \(D(K)-\gamma\beta\beta^T\) with \(\gamma=\alpha/(2-\alpha)>0\). Congruence by \(D(K)^{-1/2}\) reduces this to the identity minus a rank-one operator with sole possible nonzero eigenvalue \(\gamma R(K)\), where \(R(K)=\sum_j\beta_j^2/D_{jj}(K)\). It follows that the scalar stiffness is positive if \(R(K)<1/\gamma\), has one null direction at equality, and has one negative direction if \(R(K)>1/\gamma\). Each nonzero summand decreases strictly in \(K>0\). Hence positivity for the whole nonzero sector is equivalent to
\[
R(K_{\min})<\frac{2-\alpha}{\alpha}.
\]
Finite volume can satisfy this condition when the infinite-volume small-momentum bound fails.

## The state below threshold

Use real canonical coordinates \(v=(q,p)\) at each real Fourier mode and write the quadratic Hamiltonian as \(v^TH_Kv/2\), with \(H_K>0\). If \(J(q,p)=(p,-q)\), energy coordinates \(z=H_K^{1/2}v\) have generator \(B_K=H_K^{1/2}JH_K^{1/2}\), real skew and invertible. The symplectic form in these coordinates is \(z^TB_K^{-1}z'\) in the solution convention \(\Omega(v,v')=p^Tq'-q^Tp'\). The compatible complex structure \(B_K|B_K|^{-1}\) commutes with the evolution and gives covariance \(z^T|B_K|^{-1}z'/2\). This is the pure quasifree oscillator ground state mode by mode. The direct-sum complex structure preserves smooth Fourier data, as seen from the following bound. The representation by symmetric Fock space over the completion of these one-particle modes gives a pure quasifree state and a nonnegative generator of time translations.

The canonical scaling \(q\mapsto\sqrt K q\), \(p\mapsto p/\sqrt K\) makes the Hamiltonian matrix divided by \(K\) approach \(\operatorname{diag}(C^2,I)\) with error \(O(K^{-1})\). Here \(C\) is diagonal in local polarization coordinates with the positive bare tensor, transverse and scalar speeds and the mediator speeds in the corresponding blocks. The leading matrix is uniformly positive. The energy skew matrix divided by \(K\) is also uniformly invertible for large \(K\). Consequently the complex structure and covariance are uniformly bounded in scaled solution coordinates. Undoing the scaling uses only powers \(K^{1/2}\) and \(K^{-1/2}\). The gauge reconstruction at nonzero momentum and its transpose on test sources consist of Fourier multipliers of polynomial growth and finitely many time derivatives. Thus spatial Fourier coefficients of smooth test functions decay fast enough for the two-point mode sum on the physical tests to converge distributionally.

For the sign and normalization, in either the canonical or the scaled mode coordinates let \(P_q\) extract the configuration component and let \(\Pi_-\) project onto the negative imaginary spectrum of \(B_K\). The mode kernel on configurations is
\[
W_K(t,t')=
P_q H_K^{-1/2} e^{(t-t')B_K}|B_K|\Pi_- H_K^{-1/2} P_q^T .
\]
It is positive as a kernel by using the same orthogonal projection and \(|B_K|^{1/2}\) in both slots. Its antisymmetric part is the canonical commutator because \(|B_K|(\Pi_- - \overline{\Pi_-})=iB_K\). In scaled coordinates one also multiplies the configuration kernel by \(K^{-1}\) to recover the original configurations. The construction uses real sine and cosine pairs, or equivalently pairs \(k,-k\) in the complex spatial Fourier representation.

## The two obstructions

At equality, diagonalizing the real symmetric scalar stiffness at \(K_{\min}\) gives one free canonical pair. A nonzero time step acts by a nontrivial shear on its Weyl generators. Its invariant regular state is impossible by the discrete Weyl shear obstruction. [Frozen shear proof](https://github.com/the-omega-institute/trureturing/pull/41303)

Above threshold the negative scalar stiffness direction has Hamiltonian \((p^2-\nu^2q^2)/2\) for some \(\nu>0\). At any fixed nonzero time step it has a contracting real Weyl line and a symplectically conjugate line. Write their generators as \(U(a)\) and \(V(b)\), with \(V(b)U(a)=e^{iab}U(a)V(b)\). Invariance gives \(\omega(U(a))=\omega(U(\lambda^n a))\) for \(0<\lambda<1\), so regularity gives \(\omega(U(a))=1\) for all \(a\). In the GNS representation this means \(U(a)\) fixes the normalized state vector. Conjugating \(V(b)\) by \(U(a)\) then makes \(\omega(V(b))\) equal to its negative for \(a=\pi/b\), for every \(b\ne0\). That contradicts continuity at zero. This argument concerns regular states, including mixed states. [Hörmann, Theorem 1.11](https://doi.org/10.1007/s11005-021-01367-4) · [Narnhofer and Thirring, dilation and repulsive oscillator](https://doi.org/10.1007/BF00750681)

The homogeneous shape sector already excludes a regular stationary state on the full periodic linear algebra. The function equal to one at the zero Weyl label and zero elsewhere is a positive state on the homogeneous algebra, as seen in the twisted left regular representation of the discrete additive group of labels. It is invariant under the homogeneous symplectic flow. Its product with the stable nonzero-mode state gives a stationary, nonregular extension. The nonzero-mode algebra also need not represent tangents to nonlinear periodic solutions on its own, since such tangents must satisfy the integrated Taub constraints. [Translation Taub charges](https://github.com/the-omega-institute/trureturing-experiments/pull/1731)

## Replay

Take \(M_P^2=1\), \(\alpha=1\), \(c_2=13/12\), \(c_A^2=3/4\), one mediator with \(M^2=c_X^2=1/2\), and \(K_{\min}=1\). The stationarity threshold is \(|\beta|<1\). The script tests \(\beta=3/4,1,5/4\) using exact scalar Schur determinants. For \(\beta=3/4\), the continuum moment is \(9/8>1\). For that fixed coupling on cubic tori, the critical value is \(K_{\min}^2=1/8\), or \(L=4\sqrt2\,\pi\). The script checks the critical squared momentum and one case on either side. It also checks the positive transverse Hamiltonian form and the commutator normalization on a harmonic mode. The Gaussian state construction and the exclusion of general regular states use the arguments above.

~~~text
python3 ch39-periodic-stationary.py
~~~
