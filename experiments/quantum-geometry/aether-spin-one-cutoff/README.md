# A positive cutoff model and a logarithmic kinetic obstruction

At fixed nonzero spatial momentum the transverse matter spectrum has a positive oscillator realization for every finite energy cutoff. The cutoff cannot be removed at fixed coupling and fixed canonical wave-source normalization while keeping both nonnegative bare kinetic energy and finite low-frequency kinetic normalization. The obstruction survives the transverse shift and arbitrary static mixing. [Transverse source conventions](https://github.com/the-omega-institute/trureturing-experiments/pull/1642) · [Additional pole in the resummed response](https://github.com/the-omega-institute/trureturing-experiments/pull/1655) · [Research issue #1656](https://github.com/the-omega-institute/trureturing-experiments/issues/1656)

## Fixed momentum and large energy

Use the original massive doublet with \(C=\operatorname{diag}(1/4,3/4)\) and canonical sources \(O_A=e\cdot J/\sqrt{c_{14}}\), \(O_b=e_i(T^{0i}-J_i)\), where \(c_{14}=1/2\). Let \(\rho(\Omega,K)\) be their positive-frequency Wightman matrix. Hold \(K=|\mathbf K|>0\) fixed and let \(\Omega\to\infty\). Then
\[
 \rho(\Omega,K)=K^2\Omega^2\mathcal C+O_K(\Omega),\qquad
 \mathcal C=\sum_{c\in\{1/2,\sqrt3/2\}}
 \frac{v_cv_c^{\mathsf T}}{960\pi c^3},\qquad
 v_c=\begin{pmatrix}(1-c^2)/\sqrt{c_{14}}\\-1\end{pmatrix}.
\]
Both rank-one terms are present and the source vectors are linearly independent, so \(\mathcal C\succ0\).

For the diagonal channel with limiting speed \(c\), write \(\mathbf p=r n\), \(\mu=n\cdot\hat K\), and \(s=|\mathbf K-\mathbf p|=r-K\mu+O_K(r^{-1})\). At large energy the single radial root is \(r=\Omega/(2c)+O_K(1)\) and the energy derivative in the delta function is \(2c+O_K(r^{-2})\), uniformly in angle. This follows from the analytic large-radius expansions of the two dispersions and their derivatives. The velocity factor \(E(s)-E(r)\) equals \(-cK\mu+O_K(r^{-1})\), the phase-space factor \(r^2/(E(r)E(s))\) tends to \(1/c^2\), and \(p_e^2=r^2(e\cdot n)^2\). Including the identical-daughter factor gives \(1/(32\pi^2)\) before angular integration. The average uses \(\int_{S^2}(e\cdot n)^2\mu^2\,d n=4\pi/15\). This yields the displayed diagonal coefficients and an \(O_K(\Omega)\) error. The mixed current source vector is \(O(\Omega^{-2})\) by the asymptotic orthogonality of the species eigenvectors at the two large radii. Its energy difference and momentum each grow at most linearly, so its spectral matrix is \(O_K(1)\).

## A positive Hamiltonian at finite cutoff

Let \(\Lambda\) be a finite frequency cutoff and define \(F(s)\) with \(F(s)^{\mathsf T}F(s)=s\,\rho(s,K)/\pi\) for \(s\le\Lambda\). Use a positive oscillator bath \(X\) with stiffness multiplication by \(s^2\), with two source functionals \(F_A,F_b\) on the bath. The spectral measure has a positive energy threshold at fixed \(K\) and finite mass on bounded intervals, so these functionals are bounded at finite cutoff. Its contribution to the two-source retarded kernel is
\[
 \Pi_\Lambda(z)=\int^{\Lambda}
       \frac{s\,\rho(s,K)}{\pi(s^2-z^2)}\,ds .
\]
Use wave kinetic coefficient one and shift Lagrangian term \(+\kappa b^2/2\) with \(\kappa=K^2/2>0\). Couple both coordinates linearly to the bath with coefficient \(\sqrt g\). Eliminating the shift yields the positive bath stiffness \(T=s^2+(g/\kappa)F_b^*F_b\). Add the static \(AA\) counterterm \(g F_A T^{-1}F_A^*\). Then the reduced potential is exactly
\[
 \frac{\omega_0^2 A^2}{2}
 +\frac12\left\|T^{1/2}
       \big(X-\sqrt g\,T^{-1}F_A^*A\big)\right\|^2 .
\]
The zero-frequency Schur inverse is \(\omega_0^2\) by minimization over the bath. The bounded potential form at finite cutoff is coercive since \(T\) is bounded below and the \(A\) term is positive. The reduced kinetic energy is positive and the stiffness is a bounded positive self-adjoint operator, so the linear dynamics has real frequencies and the retarded inverse has no growing pole. This realization concerns each fixed spatial momentum. Its energy cutoff is a restriction on the bath.

## Removing the cutoff with fixed normalization

Set \(x=-z^2\) at Euclidean frequencies. Consider any static symmetric matrix \(V_\Lambda\) and any bare kinetic matrix \(Z_\Lambda\succeq0\) for the two coordinates with the prescribed canonical coupling. The Euclidean inverse is
\[
 D_\Lambda(x)=V_\Lambda+x Z_\Lambda-g\Pi_\Lambda(i\sqrt{x}).
\]
Where the shift entry is invertible, let \(S_\Lambda(x)\) be the wave Schur inverse and \(u=(1,-D_{bA}/D_{bb})^{\mathsf T}\). Differentiating the Schur complement gives
\[
 S_\Lambda'(x)=u^{\mathsf T}\left(
 Z_\Lambda+g\int^\Lambda\frac{s\,\rho(s,K)}{\pi(s^2+x)^2}\,ds
 \right)u.
\]
The integral is \((K^2/\pi)\mathcal C\log(\Lambda/\mu)+O_K(1)\) in matrix norm, uniformly for \(x\) in a fixed compact nonnegative interval. Here \(\mu>0\) is a fixed reference frequency. Minimize its quadratic form over \(u_b\) at \(u_A=1\). The minimized value is its own Schur coefficient, so a cutoff-dependent static mixing angle cannot lower the leading bound. In this model
\[
 \mathcal C_{AA}-\frac{\mathcal C_{Ab}^2}{\mathcal C_{bb}}
   =\frac{1}{240\pi(1+3\sqrt3)} .
\]
Equivalently this is the weighted variance of the two distinct wave-source coefficients in \(v_c\), with positive weights \(1/(960\pi c^3)\). Hence for fixed \(g>0\),
\[
 S_\Lambda'(x)\ \ge\
 \frac{gK^2}{240\pi^2(1+3\sqrt3)}\log(\Lambda/\mu)-O_K(1).
\]
A finite kinetic normalization in the cutoff limit is impossible in this class. The stable model above with zero bare static cross entry reaches the leading coefficient at \(x=0\). Its static spectral matrix satisfies \(\Pi_\Lambda(0)=(K^2/(2\pi))\mathcal C\Lambda^2+O_K(\Lambda)\), and therefore \(u_b(0)\to-\mathcal C_{bA}/\mathcal C_{bb}\), the minimizer of the leading quadratic form. The theorem concerns oscillator realizations with nonnegative bare kinetic energy and fixed source normalization. New short-distance degrees of freedom or a running coupling change the model assumptions. [Related singular oscillator and continuum models](https://doi.org/10.1063/5.0013032)

The replay checks the finite-cutoff static completion of the square in rational arithmetic. It also integrates the three physical matter channels at increasing energy and recovers the positive limiting Schur coefficient.

~~~sh
python3 ch39-aether-spin-one-cutoff.py
~~~
