# Self-adjoint scalar-clock reflection in the charged homogeneous model

The classical homogeneous scalar charge is conserved and its scalar coordinate is a local clock when the charge is nonzero. Its future range is finite in the expanding radiation model. The comparison with the ordinary volume Wheeler–DeWitt ordering yields a negative-exponential Schrödinger operator. Its self-adjoint extensions impose a one-parameter reflection condition at the infinite-volume end. The resulting generalized eigenmodes have zero net volume-clock current. This gives a concrete change-of-clock obstruction for the same constrained model.

## Classical clock range and scalar constraint

For the exact homogeneous expanding constraint in unit coordinate cell volume take the canonical pairs \((Q,T),(u,p),(\varphi,J)\), where \(Q=(2/3)\log(V/V_*)\), \(V>0\), and
\[
 -T^2+p^2+C_s J^2+D e^Q=0,\qquad C_s,D>0 .
\]
The expanding branch selects \(T=-H_Q\), \(H_Q=\sqrt{E^2+D e^Q}\), \(E=\sqrt{p^2+C_s J^2}\). Its scalar velocity is \(d\varphi/dQ=C_sJ/H_Q\). For \(J\ne0\), \(E>0\), this clock is strictly monotone. From any finite \(Q_0\), its signed remaining future interval is
\[
 \varphi(\infty)-\varphi(Q_0)
    =\frac{C_sJ}{E}
                \log\frac{H_{Q_0}+E}{H_{Q_0}-E}.
 \tag{1}
\]
This follows by substituting \(y=\sqrt{E^2+D e^Q}\) into the integral of \(C_sJ/H_Q\). In the past, \(d\varphi/dQ\to C_sJ/E\ne0\), giving an unbounded range. Thus a classical expanding solution has a finite future scalar-clock reading at infinite volume.

[Exact volume-clock reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/ef8b10576db5824b10c855a90082093d27fb1dd7/experiments/quantum-geometry/radiation-charged-volume-clock/README.md)

## Scalar-clock operator and endpoint conditions

Quantize the same rescaled constraint with \(T=-i\hbar\partial_Q\), \(J=-i\hbar\partial_\varphi\), and fix the conserved shear \(p\). Its equation as a second-order evolution in the scalar variable is
\[
 -C_s\hbar^2 \partial_\varphi^2\Psi=(L-p^2)\Psi,\qquad
             L=-\hbar^2\partial_Q^2-D e^Q
\]
on \(L^2(\mathbb R,dQ)\) in the volume coordinate, with \(\hbar>0\). Start with the differential operator on smooth compactly supported functions and take its minimal closure. To classify the domains, use \(z=2\sqrt D e^{Q/2}/\hbar\), with \(dQ=2\,dz/z\). The equation \(L\chi=\mathcal E\chi\) becomes
\[
 z^2\chi_{zz}+z\chi_z+(z^2+4\mathcal E/\hbar^2)\chi=0 .
 \tag{2}
\]
At the right endpoint \(z\to\infty\), both independent solutions for nonreal \(\mathcal E\) have amplitude \(O(z^{-1/2})\), by the fixed-order Hankel asymptotics. Both are square integrable there. Near \(z=0\) their Frobenius powers are \(z^{\pm\nu}\), where \(\nu^2=-4\mathcal E/\hbar^2\) and \(\operatorname{Re}\nu>0\). Only one is square integrable at zero for nonreal \(\mathcal E\). The left endpoint is limit point and the right endpoint limit circle. Hence this minimal symmetric operator has deficiency indices \((1,1)\).

For precision about the boundary coefficients, choose the exact zero-energy reference solutions
\[
 v_0=\sqrt{\frac{\pi}{2\hbar}}e^{-i\pi/4}H^{(2)}_0(z),
                               \qquad \overline{v_0}.
\]
They have nonzero constant Wronskian in \(Q\) and asymptotic leading terms \((\hbar z)^{-1/2}e^{\mp iz}\). Every vector of the maximal domain has limiting variation-of-constants coefficients \(A,B\) in this reference basis at the right endpoint. Indeed when \(L f=g\in L^2\), the derivatives of the two coefficients are bounded in modulus by constants times \(|v_0 g|\). These are integrable on a future tail since \(v_0\) and \(g\) are square integrable there. It follows that the limits exist. The reference solutions and their derivatives give the corresponding asymptotic expansions of the vector and its first derivative, with errors of order \(o(z^{-1/2})\) and \(o(z^{1/2})\), respectively. Every pair \(A,B\) occurs as the boundary data of a smooth cutoff of the reference linear combination on a future tail.

Integration by parts and the limit-point property at the left endpoint now give the boundary form
\[
 \langle f,L g\rangle-\langle Lf,g\rangle
                    =i\hbar(\overline A_f A_g-\overline B_f B_g).
\]
Its maximal isotropic lines are \(B=e^{i\theta}A\) for \(\theta\) modulo \(2\pi\). Hence all self-adjoint domains of this one-dimensional differential operator are obtained by imposing
\[
                           B=e^{i\theta} A.                     \tag{3}
\]
For real spectral values the two generalized eigenfunctions at the future end have exactly the same leading phases. Condition (3) means zero net current across this endpoint. The classification is a standard negative-exponential Sturm–Liouville result. [Dereziński and Lee, exactly solvable Schrödinger operators, Section 3.3](https://arxiv.org/abs/2409.14994)

## Reflection of volume-clock frequency modes

For positive energy \(\mathcal E=E^2>0\) let \(U_E,V_E\) be the past and future positive-volume-frequency modes with current one in the ordinary volume Wheeler–DeWitt equation. In particular \(U_E\sim e^{-iEQ/\hbar}/\sqrt{2E}\) and \(V_E\sim e^{-iz}/\sqrt{\hbar z}\). The Bessel connection formulas give
\[
 U_E=\alpha_E V_E+\beta_E \overline V_E,\qquad
 |\alpha_E|^2-|\beta_E|^2=1,\qquad
              |\beta_E|^2=\frac1{\exp(4\pi E/\hbar)-1}.
\]
The normalized phase convention is the one in the preceding ordinary Wheeler–DeWitt comparison. [Volume-clock frequency comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/f87a8566b7ff4851b0a72ba5bfd6f538934a326b/experiments/quantum-geometry/radiation-volume-clock-wdw-frequency/README.md)

For a given scalar-clock extension, a positive-energy generalized eigenfunction can be expressed as \(U_E+r_\theta(E)\overline U_E\). Its future coefficients are \(A=\alpha_E+r_\theta\overline\beta_E\), \(B=\beta_E+r_\theta\overline\alpha_E\). Equation (3) gives
\[
 r_\theta(E)=
    \frac{e^{i\theta}\alpha_E-\beta_E}
         {\overline\alpha_E-e^{i\theta}\overline\beta_E}.
 \tag{4}
\]
The denominator is nonzero by \(|\alpha_E|>|\beta_E|\). The numerator is \(e^{i\theta}\) times the conjugate of the denominator, hence \(r_\theta\) has unit modulus. Its two past volume-frequency amplitudes therefore have equal modulus and vanish in the net volume current. Pure past positive-volume-frequency data have positive current and cannot individually satisfy the self-adjoint endpoint condition (3) for any phase \(\theta\). This incompatibility concerns the current-one generalized eigenmodes and the self-adjoint scalar-clock spectral construction in the same ordinary ordering.

Substituting the normalized connection coefficients from the volume frequency comparison into (4) gives the alternative expression
\[
 r_\theta(E)=\frac{N_E}{\overline N_E}
              \frac{i e^{i\theta}-t}{1-i e^{i\theta}t},
 \qquad t=e^{-2\pi E/\hbar}.
\]
As \(E\downarrow0\), \(N_E/\overline N_E\to1\); the reflection amplitude tends to \(-1\) except at \(\theta=-\pi/2\bmod 2\pi\), where it tends to \(+1\). The exceptional condition is precisely the boundary phase of the zero-order \(J_0\) solution, bounded and nonzero at the past endpoint but outside \(L^2(dQ)\) there. For large \(E\) the fraction tends to \(i e^{i\theta}\) with error \(O(e^{-2\pi E/\hbar})\), uniformly in \(\theta\). These statements quantify the extension dependence of the reflection coefficients.

The negative spectral values of \(L\) also determine its scalar-clock domain. Write \(\mathcal E=-\hbar^2\nu^2/4\), \(\nu>0\). The only square-integrable solution as \(Q\to-\infty\) is \(J_\nu(z)\) up to a constant. It is also square integrable at the future end, and its large-\(z\) asymptotic is proportional to \(z^{-1/2}\cos(z-\pi\nu/2-\pi/4)\). Thus its future coefficient ratio is \(B/A=e^{-i(\pi\nu+\pi/2)}\). The extension has precisely these negative eigenvalues:
\[
       -\frac{\hbar^2\nu^2}{4},\qquad
          \nu>0,\qquad e^{-i(\pi\nu+\pi/2)}=e^{i\theta}.
\]
They form an unbounded negative lattice in the order parameter \(\nu\), spaced by two. Their eigenfunctions are unique up to scale. The positive continuous spectrum \([0,\infty)\) and absence of other negative spectral points follow also from the explicit resolvent and spectrum of the negative exponential operator, after the rescaling \(Q=2x\) in Section 3.3, Theorem 3.9 of Dereziński and Lee.

Fix the self-adjoint extension \(L_\theta\). The scalar-frequency group is defined on the spectral subspace for \(L_\theta\ge p^2\). There the positive operator
\[
                       G_{\theta,p}=C_s^{-1/2}\sqrt{L_\theta-p^2}
\]
is self-adjoint by functional calculus. Positive scalar charge corresponds to \(J=G_{\theta,p}\), and the scalar-time evolution is \(e^{+i\varphi G_{\theta,p}/\hbar}\), since the momentum convention is \(J=-i\hbar\partial_\varphi\). Negative charge gives the other sign. Both define unitary evolution on the chosen positive spectral subspace. All negative eigenvalues of \(L_\theta\) lie outside this subspace. The choice of extension remains in the reflected eigenmodes (4) that do enter it.

This result is for each conserved shear \(p\), and permits a direct integral of such choices preserving \(p\). It concerns the specified scalar-clock ordinary ordering. Scalar-clock boundary extensions and quantum recollapse for related homogeneous cosmologies were studied by Gielen and Menéndez-Pidal. Here the reflection coefficient ties the extensions to the exact shear-radiation-scalar normalization and the volume frequency comparison of this model. [Unitarity, clock dependence and quantum recollapse in quantum cosmology](https://arxiv.org/abs/2109.02660)

## Replay

The companion checks pinned canonical volume reduction, the classical scalar-clock future range, the boundary form, the unit-modulus reflected volume amplitude, and the negative-order lattice.

~~~sh
python3 -B ch39-radiation-scalar-clock-reflection.py
~~~
