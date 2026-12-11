# Finite regular scalar mode quantum null stress at the positive-area horizon

The continuous scalar modes of the positive-area radiation endpoint have a finite symplectic normalization. Quantizing a single nonzero longitudinal frequency pair already gives a divergent affine-integrated null stress. Subtracting the vacuum in the oscillator representation of that pair leaves a positive excitation contribution with the same divergence.

## A regular real Fourier pair

Use the exact affine horizon metric with transverse area radius \(a(\xi)=a_c+d\xi^{1/3}\), \(a_c,d>0\), and constant null coefficient \(\nu>0\). Let \(k\ne0\) be an allowed longitudinal Fourier frequency. Select a real transverse Laplacian eigenfunction \(\chi\), normalized by \(\int|\chi|^2\,dy\,dz=1\). Let \(L_x\) be the period of the longitudinal coordinate \(\phi\).

The continuous regular scalar solution associated with this mode is analytic in \(s=\xi^{1/3}\), with \(v(0)=1\). Its affine derivative has the asymptotic

\[
 |v'(\xi)|^2\sim D_k\,\xi^{-4/3},\qquad
 D_k=\frac{k^2d^2}{a_c^2(\nu^2+9k^2)}>0.
\]

[Regular mode and conserved symplectic current](https://github.com/the-omega-institute/trureturing-experiments/blob/c951441b17bc68a233757e6d8d7dca58645111da/experiments/quantum-geometry/radiation-null-horizon-scalar-flux/README.md)

Represent the real two-dimensional solution space as

\[
 \Psi(\xi,\phi,y,z)=
 \sqrt{2/L_x}\,\chi(y,z)\left[
    X\,\operatorname{Re}(v(\xi)e^{ik\phi})
    +Y\,\operatorname{Im}(v(\xi)e^{ik\phi})\right],
\]

where \(X,Y\) are real coefficients. The symplectic pairing of regular horizon traces is

\[
 \Omega(U,V)=-a_c^2\int(U\partial_\phi V-V\partial_\phi U)
                              \,d\phi\,dy\,dz .
\]

In the normalized real cosine and sine coordinates its absolute symplectic area is \(2a_c^2|k|\). The symplectic orientation can be fixed so that the quantized coordinate commutator is

\[
 [\widehat X,\widehat Y]=i\kappa_k,\qquad
             \kappa_k=\frac{\hbar}{2a_c^2|k|}>0.
\]

This uses the translation-invariant pure oscillator complex structure of this regular pair, with the sign of one coordinate chosen consistently with the symplectic orientation.

## Positive null stress on the affine interval

For the minimally coupled real scalar the null contraction of the stress tensor by \(\partial_\xi\) is \((\partial_\xi\Psi)^2\). The metric has \(g_{\xi\xi}=0\), so the trace and mass terms drop out of this contraction. Orthogonality of the sine and cosine gives the exact spatial integral

\[
 \mathcal T_k(\xi)
   =\int(\partial_\xi\Psi)^2\,d\phi\,dy\,dz
   =|v'(\xi)|^2(X^2+Y^2).
\]

The same identity holds as a positive operator quadratic form upon quantizing \(X,Y\). Indeed the cross term, including its symmetrization, integrates to zero. Introducing \(A=(\widehat X+i\widehat Y)/\sqrt{2\kappa_k}\) gives the positive oscillator identity

\[
 \widehat X^2+\widehat Y^2
      =\kappa_k(2A^\dagger A+1).
\]

Thus the affine-integrated stress from a cutoff \(\epsilon>0\) to a fixed regular reading \(\xi_1>\epsilon\) has a positive form proportional to the oscillator energy,

\[
 \int_\epsilon^{\xi_1}\mathcal T_k(\xi)\,d\xi
       = I_k(\epsilon)\,\kappa_k(2A^\dagger A+1),\qquad
 I_k(\epsilon)=\int_\epsilon^{\xi_1}|v'(\xi)|^2\,d\xi .
\]

The asymptotic of the regular mode gives

\[
                         I_k(\epsilon)\sim3D_k\epsilon^{-1/3}.
\]

For example, for every positive tolerance the integrand is between \(D_k(1\pm\delta)\xi^{-4/3}\) below some fixed positive reading. Integration on that segment and multiplication by \(\epsilon^{1/3}\) give the limit, since the rest of the integral is finite. The same exponent applies if the integral incorporates the physical transverse area weight \(a^2\), which multiplies the coefficient by \(a_c^2\).

The integrated operator form therefore has a universal lower bound \(\kappa_k I_k(\epsilon)\) on normalized states, including the vacuum and arbitrary mixtures or squeezed states. The finite-cutoff vacuum-subtracted observable within this oscillator representation equals \(2\kappa_k I_k(\epsilon)A^\dagger A\). Consequently its expectation diverges with the same leading power for every normal state whose expected occupation \(n\) satisfies \(0<n<\infty\), with coefficient \(6D_k\kappa_k n\). For a state of infinite expected occupation, the positive excitation contribution is already infinite at every sufficiently small positive affine reading.

This calculation concerns one specified regular mode pair of a minimally coupled test scalar, its quadratic stress contraction, and subtraction relative to its pure oscillator vacuum. It supplies a finite-mode obstruction for retaining a regular excited pair with finite integrated affine null energy. The full renormalized stress tensor and a self-consistent evolution with the metric remain open.

## Both nonzero-frequency branches

Retain both the regular branch \(v_A\) and the oscillatory branch \(v_B=\xi^{-ik/\nu}(1+O(\xi^{1/3}))\), with the same real spatial frequency pair. Their conserved sesquilinear current is diagonal with opposite signs, by polarization of the current identity for arbitrary complex branch coefficients. Thus there are two real canonical planes with commuting cross coordinates, and the two symplectic areas are opposite with magnitude \(2a_c^2|k|\).

For the affine integral define
\[
 \alpha=\int_\epsilon^{\xi_1}|v_A'|^2d\xi,\quad
 \beta=\int_\epsilon^{\xi_1}|v_B'|^2d\xi,\quad
 \gamma=\int_\epsilon^{\xi_1}\overline{v_B'}v_A'd\xi.
\]
Their positive Gram matrix gives
\[
 \alpha\sim3D_k\epsilon^{-1/3},\qquad
 \beta\sim(k/\nu)^2\epsilon^{-1},\qquad
 |\gamma|\le \int_\epsilon^{\xi_1}|v_A'v_B'|d\xi
                                  =O(\epsilon^{-2/3}).
\]
The leading derivative of the oscillatory branch is \((-ik/\nu)\xi^{-ik/\nu-1}\), and the analytic factor contributes a relative \(O(\xi^{1/3})\) correction.

An orientation-preserving rotation within one real plane makes the cross coefficient \(\gamma\) real and nonnegative. In these coordinates denote the planes by \((X_A,Y_A)\), \((X_B,Y_B)\), with commutators \(i\kappa_k\) and \(-i\kappa_k\), respectively. The integrated stress is the positive symmetric form
\[
 \alpha(X_A^2+Y_A^2)+\beta(X_B^2+Y_B^2)
                       +2\gamma(X_AX_B+Y_AY_B).
\]
Complete the square in the second plane. The shifted pair
\((X_B+\frac{\gamma}{\beta}X_A,Y_B+\frac{\gamma}{\beta}Y_A)\)
has commutator \(i\kappa_k((\gamma/\beta)^2-1)\), and the remaining first-plane form has coefficient \(\alpha-\gamma^2/\beta\ge0\). The uncertainty inequality for the shifted pair yields the ground lower bound \(\kappa_k\beta(1-\gamma^2/\beta^2)\) for all sufficiently small \(\epsilon\). The product oscillator vacuum in the two planes has expectation \(\kappa_k(\alpha+\beta)\), since the cross expectations vanish. These bounds determine the exact leading optimal integrated bare stress even over cutoff-dependent states:
\[
 \inf_{\|\psi\|=1}\left\langle\psi,\int_\epsilon^{\xi_1}
                      \widehat{\mathcal T}_{k,\mathrm{both}}\,d\xi\ \psi\right\rangle
    \sim \kappa_k(k/\nu)^2\epsilon^{-1}.
\]
The infimum is understood on the positive quadratic form domain. The full canonical pair of branches thus has a stronger divergence than the continuous regular subspace.

## Zero longitudinal frequency and the canonical partner of the regular solution

For \(k=0\), choose a normalized real transverse profile and a longitudinal constant mode of coordinate norm one. Let \(f\) be the real regular solution with \(f(0)=1\), and choose the other real solution \(g\) on a sufficiently short positive affine interval by reduction of order,

\[
 g=f\int^\xi\frac{ds}{a(s)^2 F(s)f(s)^2},
 \qquad a^2F(fg'-f'g)=1.
\]

The upper limit denotes an antiderivative with an arbitrary finite integration constant. Since \(f=1+O(\xi)\), the function is nonvanishing on this interval. The regular derivative tends to

\[
 f'(0+)=-\frac{|k_\perp|^2+\mu^2 a_c^2}{4\nu^2a_c^2},
\]

as follows either from the first nonzero Frobenius coefficient or from the \(k=0\) divergence equation. Also \(F\sim \xi\), so \(g\) has a logarithmic singularity and \(g'\sim(a_c^2\xi)^{-1}\). A field retaining only the regular \(k=0\) solution has zero symplectic pairing. The two branches together have absolute symplectic area \(2\nu\), by the displayed Wronskian and the densitized normal derivative. With suitably oriented coordinates \(X,Y\), their quantized commutator is \(i\kappa_0\), where \(\kappa_0=\hbar/(2\nu)\).

Let \(I(\epsilon)\) be the symmetric real matrix whose entries are the integrals of \(f'^2,f'g',g'^2\) from \(\epsilon\) to a fixed sufficiently small regular \(\xi_1>0\). The integrated positive null-stress form is the symmetric quantization of \(I_{11}X^2+2I_{12}XY+I_{22}Y^2\). If the transverse eigenvalue or scalar mass is positive, then

\[
 I_{11}\to M=\int_0^{\xi_1}f'^2d\xi>0,\qquad
 I_{22}\sim a_c^{-4}\epsilon^{-1},\qquad
 I_{12}=O(\log(1/\epsilon)).
\]

Thus \(I(\epsilon)\) is positive definite for sufficiently small \(\epsilon\) and \(\det I(\epsilon)\sim M a_c^{-4}\epsilon^{-1}\). Completing the square makes the strictly positive quadratic form a rescaled canonical oscillator; its ground lower bound is \(\kappa_0\sqrt{\det I(\epsilon)}\). In particular the bound diverges as \(\kappa_0\sqrt M/(a_c^2\sqrt\epsilon)\), uniformly over states, even if the state changes with the cutoff. The finite regular classical branch alone cannot carry the canonical partner with finite quantum affine stress.

For the massless spatially constant mode, \(f=1\) and \(I_{11}=I_{12}=0\). The form is \(I_{22}Y^2\). Its infimum is zero for each fixed cutoff. In a regular Schrödinger representation any fixed normal state has strictly positive or infinite expectation of \(Y^2\), because the quadrature has no normalizable zero eigenvector. Its integrated stress therefore diverges as the cutoff decreases. This particular sector permits cutoff-dependent squeezing with arbitrarily small stress; a strictly positive uniform lower bound requires the nonconstant transverse profile or positive mass.

## Replay

The standard-library companion verifies the immutable regular scalar mode source, the oscillator form identity, the positive coefficient and the affine cutoff growth, two-branch form bounds, and the zero-longitudinal-frequency Gram matrix.

~~~sh
python3 -B ch39-radiation-horizon-quantum-null-stress.py
~~~
