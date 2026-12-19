# Small-charge averaging of the finite-mode endpoint stress

The small-charge transfer for a fixed longitudinal Fourier mode produces a rapidly rotating canonical pair. For finitely many modes on a fixed torus, the rotation angles share a single fast phase. Averaging a small positive background charge interval therefore dephases a weighted total occupation number while retaining coherences within its eigenspaces. The resulting joint endpoint stress law holds for every fixed normal state of the retained modes.

## Exact quadratic readout

Fix a finite list of distinct orthonormal real spatial modes with nonzero longitudinal wave numbers \(k_j=n_j k_{\min}\), \(n_j\in\mathbb Z\setminus\{0\}\), where \(k_{\min}>0\) is the fundamental wave number. Keep the reference shear \(S>0\), Einstein coupling \(\kappa>0\), common radiation background and reference slice fixed. For a positive homogeneous background scalar charge \(J\), put
\[
 L_J=\sqrt{S^2+3\kappa J^2/2},\qquad \delta=(1-S/L_J)/3 .
\]
At the fixed slice the retained real field and momentum amplitudes are independent canonical pairs. For clarity \(J\) is a classical background parameter. Its distribution below describes averaging different prescribed backgrounds applied to the same initial mode state.

In each mode let \(c_j\in\mathbb R^2\) be the zero-charge oscillatory reference coefficients, with \(\omega_{j,0}=|k_j|/b_{0,0}\). Their symplectic form is \(S\omega_{j,0}\,dc_{j,1}\wedge dc_{j,2}\), because the reference state vector is \((\chi,\Pi/(S\omega_{j,0}))\) and the past oscillator rotation has determinant one. Let \(C_{j,J}=(c_{1,j,J},c_{2,j,J})\) be the coefficients in the normalized charged endpoint Bessel basis. Its symplectic form is \((4\delta L_J/\pi)\,dc_{1,j,J}\wedge dc_{2,j,J}\). Indeed the endpoint data in \(\chi=A+B\log t+o(1)\) satisfy \(B=(4\delta/\pi)c_{2,j,J}\) and \(A=c_{1,j,J}+\ell_{j,J}c_{2,j,J}\) for a real scalar \(\ell_{j,J}\). The endpoint symplectic form \(L_J\,dA\wedge dB\) gives the stated normalization.

Use the canonical reference and endpoint pairs
\[
 X_j=\sqrt{S\omega_{j,0}}\,c_j,\qquad
 X_{j,J}=\sqrt{4\delta L_J/\pi}\,C_{j,J}.
\]
The exact map from the fixed slice to these pairs is linear and symplectic. The fixed-data transfer gives, in matrix norm,
\[
 X_{j,J}=(R(\theta_j(J))+o(1))X_j,\qquad
 \theta_j(J)=|n_j|\Theta(J)-\pi/4,\quad
 \Theta(J)=\frac{k_{\min}}{2\delta b_{0,J}} .
 \tag{1}
\]
Here \(R(\theta)\) is the real two-dimensional rotation with first row \((\cos\theta,-\sin\theta)\). The factor \(\sqrt{L_J\omega_{j,J}/(S\omega_{j,0})}\) in converting the transfer to canonical pairs tends to one. Convergence of both columns of the finite transfer matrix proves the matrix error statement. [Rotating charged endpoint transfer](https://github.com/the-omega-institute/trureturing-experiments/blob/182487f8e0c1c26cfe74cd6416a100714caf54d3/experiments/quantum-geometry/radiation-charged-test-field-transfer/README.md)

Quantize each \(X_j=(q_j,p_j)\) on its Schrödinger oscillator space with \([q_j,p_l]=i\hbar\mathbf1_{j=l}\). The spatially averaged bare test stress relative to the homogeneous scalar has a quadratic endpoint readout in each mode:
\[
 Z_{j,J}=\frac{L_J^2 B_j^2}{J^2}
      =\lambda_J X_{j,J,2}^2,\qquad
 \lambda_J=\frac{4\delta L_J}{\pi J^2}
      =\frac{2\kappa}{\pi(L_J+S)}
      \longrightarrow \lambda_0=\frac{\kappa}{\pi S}.
 \tag{2}
\]
The readout is the square of a real linear quadrature, defined by spectral calculus. The same ratio holds for the leading comoving energy and longitudinal affine null flux. For finitely many orthonormal real modes, torus averaging removes cross terms in the temporal and spatial derivative terms, so the sum of (2) is the normalized total endpoint readout. Quadratures belonging to distinct modes strongly commute.

## State continuity and charge averaging

Let \(N_j=(q_j^2+p_j^2)/(2\hbar)-1/2\) be the occupation number of the reference oscillator. It generates rotations with
\[
 e^{-i\theta N_j}(q_j,p_j)^{\mathsf T}e^{i\theta N_j}
                         =R(\theta)(q_j,p_j)^{\mathsf T}.
\]
Use the rotation unitaries \(U_J=\exp(i\sum_j\theta_j(J)N_j)\). The joint law of (2) in any fixed normal state \(\rho\) differs in total variation by \(o(1)\) from the joint law of \((\lambda_0 p_j^2)_j\) in \(U_J\rho U_J^*\). To prove this, regard the square root of (2) before squaring as the real row vector \(\sqrt{\lambda_J}X_{j,J,2}\). By (1) it differs in coefficients by \(o(1)\) from \(\sqrt{\lambda_0}(\sin\theta_j\,q_j+\cos\theta_j\,p_j)\). Its length tends to \(\sqrt{\lambda_0}>0\) and its angular difference from the target row tends to zero. A rotation by that angular difference and a dilation with ratio tending to one realize its readout as the same \(p_j^2\) spectral measurement conjugated by oscillator rotations and dilations. The correcting unitaries tend strongly to the identity after pulling them back through the rotations \(U_J\). For the dilations this follows from strong continuity of the one-parameter group and compactness of the finite product of rotation circles. Strong continuity of unitary conjugation in trace norm on trace-class states follows by finite-rank approximation. Applying the joint spectral measurement contracts trace distance. This also shows that the \(o(1)\) holds uniformly on \(0<J\le J_0\) as \(J_0\downarrow0\).

In particular along any charge sequence with \(\Theta(J)\) converging modulo \(2\pi\), the joint law converges in total variation to the corresponding rotated-reference law. To average the background charge, let \(J=\epsilon x\) for \(x\) in a fixed interval \([a,b]\subset(0,\infty)\) with a fixed integrable probability density \(w(x)\). Smoothness of \(b_{0,J}\) in \(J^2\) and the exact formula for \(\delta\) give
\[
      \Theta(J)=A J^{-2}+B+O(J^2),\qquad
                  A=2S^2 k_{\min}/(\kappa b_{0,0})>0.
\]
For every nonzero integer \(m\), the average of \(e^{im\Theta(\epsilon x)}\) tends to zero. The error from \(O(\epsilon^2x^2)\) is uniformly small on the interval, and the remaining expression is a Fourier transform at frequency \(mA/\epsilon^2\) after changing variable \(x\mapsto x^{-2}\). The transformed density is integrable, so the limit follows from Riemann–Lebesgue.

Define \(W=\sum_j|n_j| N_j\) and \(U_*=\exp(-i(\pi/4)\sum_jN_j)\). The averaged limit state for measurement of \((\lambda_0p_j^2)_j\) is
\[
 \rho_* = U_*\left(\sum_{\ell\ge0} P_\ell\rho P_\ell\right)U_*^*,
                 \qquad P_\ell=\mathbf1_{\{W=\ell\}} .
 \tag{3}
\]
Indeed \(U_J=U_*e^{i\Theta(J)W}\). On each finite number-state compression, the vanishing of the nonzero Fourier coefficients gives (3) in trace norm. Finite-rank number projections approximate any normal state in trace norm, and both the charge-averaged and limiting channels contract trace distance. The series in (3) defines the trace-class block diagonal state, equivalently the average over the rotation circle. No finite-energy hypothesis is used for the joint limiting law. If there is just one mode, (3) is number dephasing. For two distinct longitudinal magnitudes \(1,2\), the off-diagonal matrix element between \(|2,0\rangle\) and \(|0,1\rangle\) survives, up to the fixed unitary \(U_*\), since both have weighted occupation two. The shared charge parameter therefore retains those off-diagonal matrix elements in the state.

## Dependence on charge resolution

The scale of charge uncertainty determines whether the averaging in (3) occurs. Let the center \(j>0\) tend to zero, and average \(J=j+\sigma_j x\), where \(x\) has a fixed integrable probability density supported on a bounded interval and \(\sigma_j=o(j)\). Write \(\widehat w(t)=\int e^{-itx}w(x)\,dx\). Smooth dependence of the exact \(b_{0,J}\) and \(\delta/J^2\) on \(J^2\) gives
\[
 \Theta'(J)=-2A J^{-3}+O(J),\qquad
 \Theta''(J)=6A J^{-4}+O(1).
\]
For a subsequence with central phase \(\Theta(j)\to\theta\) modulo \(2\pi\), if \(\sigma_j/j^3\to c\in[0,\infty)\), then the limiting averaged state is
\[
 U_* e^{i\theta W}
      \left(\int w(x)e^{-2iAcxW}\rho e^{2iAcxW}\,dx\right)
             e^{-i\theta W}U_*^* .
\]
In particular its matrix block between weighted occupations \(a,b\) before conjugation by \(U_*e^{i\theta W}\) is multiplied by \(\widehat w(2Ac(a-b))\). To prove this, on the bounded support of \(x\) the Taylor remainder after the linear term is \(O(\sigma_j^2/j^4)\), which tends to zero when \(c\) is finite. The linear phase increment tends uniformly to \(-2Acx\). Bounded convergence on finite number-state compressions and then trace-norm approximation give the asserted channel. At \(c=0\) the state has the central rotation with no averaging of its relative phases.

If \(\sigma_j/j^3\to\infty\), then the limit is (3) without a subsequence. Indeed for any nonzero integer \(m\), the phase \(m\Theta(j+\sigma_j x)\) on the fixed compact support interval has derivative comparable in modulus to \(|m|\sigma_j/j^3\) and has monotone derivative for small \(j\). For smooth approximations of \(w\), integration by parts gives a bound tending to zero, since the reciprocal derivative has total variation of order \(j^3/(|m|\sigma_j)\). Approximation in \(L^1\) gives the same limit for the specified density. This removes all off-diagonal weighted-occupation blocks. In each resolution regime, the exact endpoint stress law has the corresponding joint limit in total variation by the same uniform quadrature approximation. The scale \(j^3\) thus quantifies how accurately the background charge must be resolved to retain a selected rotation rather than its average.

## Coherence measured by squared quadratures

Every joint spectral projection of \((p_j^2)_j\) commutes with parity \((-1)^{N_j}\) in each mode. This follows because parity changes the sign of \(p_j\). Hence the joint stress law depends only on the blocks of \(\rho_*\) with fixed parity in each mode. For example the matrix element between \(|2,0\rangle\) and \(|0,1\rangle\) survives (3) at longitudinal magnitudes \(1,2\), and the parity selection rule sets its contribution to every joint stress probability to zero.

A coherence within a shared parity sector can affect a bounded stress event. At the same magnitudes, let \(a=|4,0\rangle\), \(b=|0,2\rangle\), and take the input \((a-ib)/\sqrt2\). Both vectors have weighted occupation four and individually even parity in each mode. The fixed factor \(U_*\) sends this superposition to \(-(a+b)/\sqrt2\), so the limiting state in (3) is the equal coherent sum. Independent number dephasing would instead produce the equal mixture of the two vectors. In the dimensionless momentum coordinate \(y=p/\sqrt{\hbar}\), momentum number states have wave functions \((-i)^n h_n(y)\), with \(h_n\) the real normalized Hermite functions. For the event
\[
       0\le \lambda_0 p_j^2\le \lambda_0\hbar r^2,\qquad j=1,2,
\]
the probability of the coherent sum minus that of the mixture is
\[
       -\left(\int_{-r}^r h_4(y)h_0(y)\,dy\right)
        \left(\int_{-r}^r h_0(y)h_2(y)\,dy\right).
\]
It is strictly positive for small \(r>0\), because \(h_4(0)>0\), \(h_0(0)>0\), and \(h_2(0)<0\). This proves dependence of the stress law on a coherence that survives the shared phase average.

For the bounded test function \(g(Z)=\exp[-(Z_1+Z_2)/(\lambda_0\hbar)]\), the difference of expectations is exactly \(\sqrt3/64\). To compute it, the Hermite generating integral is
\[
 \int_{\mathbb R} e^{-(1+\tau)y^2}e^{2uy-u^2}\,dy
     =\sqrt{\frac{\pi}{1+\tau}}
                       e^{-\tau u^2/(1+\tau)} .
\]
Reading the even coefficient and including the momentum-space number phase gives
\[
 \langle 2m|e^{-\tau p^2/\hbar}|0\rangle
 =\frac{\sqrt{(2m)!}}{2^m m!\sqrt{1+\tau}}
                 \left(\frac{\tau}{1+\tau}\right)^m .
\]
At \(\tau=1\), the factors for \(m=2\) and \(m=1\) are \(\sqrt3/16\) and \(1/4\), respectively. Their product is the cross term for the coherent state. Since \(0\le g\le1\), the expectation gap also gives a lower bound \(\sqrt3/64\) on the total variation from the independently dephased law.


## Mean of the limiting law

If \(\sum_j\operatorname{tr}(\rho N_j)<\infty\), the limiting mean of the total readout, and the limit of its charge-averaged means, both equal
\[
     \frac{\kappa\hbar}{\pi S}
                 \sum_j\big(\operatorname{tr}(\rho N_j)+1/2\big).
\]
For the statement about means, the fixed finite second-moment matrix in the quadratures makes (1)–(2) converge uniformly to the corresponding rotated expressions at the level of each expectation. The charge averaging removes the \(e^{\pm 2i|n_j|\Theta(J)}\) terms in the rotation of \(p_j^2\), leaving half the expectation of \(q_j^2+p_j^2\). This proves the formula directly without deducing moment convergence from total variation. The reference oscillator vacuum attains the lower mean \(\kappa\hbar/(2\pi S)\) per mode. The result concerns finite-mode bare endpoint observables on prescribed backgrounds. The continuum stress and its semiclassical backreaction remain open.

## Replay

The standard-library companion verifies the pinned fixed-slice transfer, canonical and stress factors, oscillatory charge averaging, and the two-mode probability witness with finite Hermite quadrature.

~~~sh
python3 -B ch39-radiation-charged-stress-phase-average.py
~~~
