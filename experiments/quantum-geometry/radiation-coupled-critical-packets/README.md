# Critical-source norm loss in the coupled radiation Hamiltonian

The actual two-standing-mode marked ADM radiation polynomial has a pure second-mode double characteristic at its first principal transition. Its negative mixed transverse quadratic persists into the postcritical region. We use the positive-drift analytic clock and the real weak limit of total-occupation cutoffs, together with the incoming unitary endpoint.

For each fixed transverse Hermite index and sufficiently large initial longitudinal radius \(R\), we construct a normalized Hilbert input whose joint weak real propagation from the critical source has norm at most \(C R^{-2/3}\) at any fixed strictly postcritical target in the drift interval. The inputs can be chosen with disjoint longitudinal support, giving an orthonormal sequence in either first-oscillator parity. The forward squared-norm defect therefore has essential norm one and infinite rank in both sectors. The incoming unitary endpoint gives the same conclusion for precritical sources.

The proof uses exact noncaustic characteristics of a scaled scalar Hamiltonian that includes the instantaneous transverse eigenvalue. The selfsimilar comparison determines the escaping ray geometry, and the full coupled polynomial produces an inverse-radius transport correction determined by the transverse gap and longitudinal velocity together. Uniform residual estimates and transported damping permit the positive shift to tend to zero at each fixed \(R\).

[Two-mode coefficients and drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [First principal characteristic geometry](https://github.com/the-omega-institute/trureturing-experiments/issues/2506) · [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/issues/2513) · [Critical selfsimilar comparison](https://github.com/the-omega-institute/trureturing-experiments/issues/2522)

For all times use the increasing analytic clock of the drift theorem, including its real scalar phase. Denote the original real joint weak propagator by \(V(t,s)\). The lower shifted evolution is contractive, has a unique positive-shift variational solution, and has weak real boundary limits at every fixed pair. The real ordered composition identity holds at almost every intermediate time for all ordered endpoints. We also use the incoming unitary endpoint and its crossing factorization as in the preceding results.

## Escaping scalar characteristics in the scaled packet

Let the real critical reading be time zero after the increasing analytic reparameterization of the actual coupled polynomial. A fixed longitudinal canonical shear puts the pure second-mode repeated direction at zero slope, leaving the position coordinate \(x\) unchanged. The longitudinal principal symbol is \(x^4 f(t,\xi/x)\), where
\[
 f(0,0)=f_y(0,0)=0,\qquad
 f_t(0,0)=\kappa>0,\qquad f_{yy}(0,0)=-2a<0 .
\]
The positive drift and the pure-mode threshold certificate give the two strict signs. The fixed shear is implemented by a unitary quadratic chirp, which maps the Schwartz space and the oscillator form scale onto themselves. The transverse quadratic on the pure ray is negative definite in the two-dimensional transverse phase variables.

Choose a large radius \(R\), and set
\[
 \epsilon=R^{-2/3},\qquad h=\epsilon^2,\qquad
 x=RX,\quad \xi=R^{1/3}\Xi,\quad t=h\tau .
\]
The unitary change in the longitudinal Hilbert variable is \(v(X)=\sqrt R\,u(RX)\). The scaled equation is \(ih\partial_\tau v=P_\epsilon^w v\), using semiclassical Weyl quantization at parameter \(h\) in the longitudinal pair and ordinary Weyl quantization in the transverse pair. Its pure quartic part is
\[
 p_\epsilon(\tau,X,\Xi)=X^4 f_\epsilon(\tau,Y),\quad
 Y=\Xi/X,\quad f_\epsilon(\tau,Y)=\epsilon^{-2} f(h\tau,\epsilon Y).
\]
On bounded \((\tau,Y)\)-sets, the coefficients \(f_\epsilon\) converge smoothly to \(\kappa\tau-a Y^2\) with error \(O(\epsilon)\). In particular the expression extends smoothly to \(\epsilon=0\). The scalar part of the finite terms of lower degree and the instantaneous eigenvalue of the full transverse quadratic described in (T1)–(T3) give a real effective scalar Hamiltonian \(P_\epsilon^{\rm eff}=e_\epsilon\).

For a fixed transverse index \(n\), put \(\ell=X^{-2}\) for \(X>0\) and write
\[
 P_\epsilon^{\rm eff}=\ell^{-2}F_\epsilon(\tau,Y,\ell),
 \qquad
 F_\epsilon=f_\epsilon+\ell q_\epsilon(\tau,Y,\sqrt\ell).
 \tag{C1}
\]
The scalar-only quadratic terms scale as \(\epsilon X^2\) times a polynomial in \(\epsilon Y\), the scalar linear terms as \(\epsilon^{5/2}X\) times an affine polynomial in \(\epsilon Y\), and the constant as \(\epsilon^4\). The scalar constant is retained in the residual together with the transverse-only terms, as in (T1). The instantaneous eigenvalue including the displayed quadratic and linear scalar terms has the form \(\epsilon X^2\lambda_n(\tau,X,Y)\) with a uniformly negative-definite underlying transverse quadratic. The matrix and its eigenvalue are smooth functions of \((\tau,Y,\sqrt\ell)\) on bounded sets for small \(\epsilon\), including \(\ell=0\). Consequently \(q_\epsilon=O(\epsilon)\) with all fixed-order derivatives on these compact sets. In particular the result admits expansion and differentiation with respect to \(\sqrt\ell\). The convergence to the comparison Hamiltonian holds uniformly for finite \(\ell\) on the region used below.

Fix \(u_0>0\), a family of initial labels \(A\in[3/4,9/4]\), and the real initial scalar phase
\[
 S_0(X)=-u_0X^{4/3},\qquad \Xi(0,A)=S_0'(A),\qquad X(0,A)=A .
 \tag{C2}
\]
We first analyze the comparison flow at \(\epsilon=0\). Let \(V(\eta)>0\), \(L(\eta)=1+(4/3)\eta V(\eta)\), and
\[
 j(\eta)=\int_0^\eta V(v)/L(v)\,dv
\]
be the comparison profiles from the exact selfsimilar eikonal. The outgoing trajectories obey
\[
 X=A e^{j(\eta)},\qquad
 \tau=\eta X^{-4/3},\qquad
 \dot X=X^{7/3}V(\eta),\qquad \eta\ge0 .
 \tag{C3}
\]
The selfsimilar model gives \(V(\eta)\asymp\sqrt{1+\eta}\) and
\(j(\eta)=(3/4)\log\eta+C_j+O(\eta^{-3/2})\) at infinity. Each ray therefore reaches \(X=\infty\) in the finite scaled time \(e_0(A)=e^{-4C_j/3} A^{-4/3}>0\). At a fixed \(X\ge A\), the time of passage \(\tau_0(X,A)\) is strictly decreasing in its initial label:
\[
 \partial_A\tau_0(X,A)
   =-\frac{X^{-4/3}}{A j'(\eta)}<0,\qquad
 \lim_{X\to\infty}\partial_A\tau_0(X,A)
   =-\frac{4e_0(A)}{3A}<0 .
 \tag{C4}
\]
These formulas follow from \(j'(\eta)>0\) and (C3). The comparison slopes are bounded throughout the packet. At a fixed sufficiently large \(X\) and beyond, their scaled times are in a compact subset of \((0,\infty)\). Their slope approaches the outgoing root
\(\rho_0(\tau)=-\sqrt{\kappa\tau/a}\) with difference \(O(X^{-2})\). Indeed \(Y=S_X/X=-(4/3)X^{-2/3}k(\eta)\) and \(k(\eta)=\sqrt{\kappa/c}\sqrt\eta+O(\eta^{-1})\), where \(c=16a/9\). This bound is uniform in the initial compact label interval.

### Uniform compactification at escape

Hamilton's equations for (C1) give
\[
 \dot\ell=-2F_{\epsilon,Y},\qquad
 \dot Y=-4F_\epsilon/\ell+2F_{\epsilon,\ell},
 \qquad
 \frac{d\tau}{d\ell}=-\frac1{2F_{\epsilon,Y}},\qquad
 \ell\frac{dY}{d\ell}
      =\frac{2F_\epsilon-\ell F_{\epsilon,\ell}}{F_{\epsilon,Y}} .
 \tag{C5}
\]
Here dots denote differentiation in the scaled time. For example \(\dot X=X^3 F_{\epsilon,Y}\), and differentiating the explicit power \(X^4 F(\Xi/X,X^{-2})\) in Hamilton's momentum equation produces the second identity. Ordinary continuous dependence of smooth finite-dimensional ODEs, including their variational equations of arbitrary fixed order, gives perturbation convergence on the compact ray segment from the initial family until a fixed large \(X_0\). On this segment the outgoing longitudinal velocity of the comparison flow has a positive minimum. The nearby perturbed rays reach the same \(X_0\), their slopes and time-of-passage maps are smoothly close, and their fixed-position time derivatives in the label remain negative by (C4). One may use \(X\) as the independent variable on a neighborhood of this compact segment. If needed the smooth coefficient extension gives a short continuation to negative time to include the initial slice in this parametrization.

We prove that the convergence persists to infinity. Put \(\ell_0=X_0^{-2}\). For \(\tau\) in a compact neighborhood of the resulting positive passage and escape times, the equation \(f_\epsilon(\tau,\rho_\epsilon(\tau))=0\) has a smooth outgoing root with \(g_\epsilon=f_{\epsilon,Y}(\tau,\rho_\epsilon)>c_0>0\). This follows from the corresponding strict root of the comparison polynomial on that time interval. The root and all its fixed-order derivatives are close to the comparison root. Let
\[
 Z=Y-\rho_\epsilon(\tau),\qquad J=Z/\ell,\qquad
 b_\epsilon(\tau)=
 \frac{q_\epsilon(\tau,\rho_\epsilon,0)+\rho_\epsilon'(\tau)/2}{g_\epsilon(\tau)}.
\]
Taylor expansion of (C5) gives the regular-singular system
\[
 \ell J_\ell=J+b_\epsilon(\tau)+\mathcal R_\epsilon(\tau,J,\sqrt\ell),
 \qquad
 \tau_\ell=-(2F_{\epsilon,Y})^{-1}.
 \tag{C6}
\]
On a bounded \(J\)-set the remainder is \(O(\sqrt\ell+\ell |J|+\ell |J|^2)\). This follows from
\(2f_\epsilon/f_{\epsilon,Y}=2Z+O(Z^2)\) and
\(2(\ell q_\epsilon)-\ell\partial_\ell(\ell q_\epsilon)
=\ell q_\epsilon(\tau,Y,0)+O(\ell^{3/2})\).
The \(\rho_\epsilon'/2\) term results from subtracting \(\rho_\epsilon'\tau_\ell\) from \(Y_\ell\). The remainder is smooth in \(\sqrt\ell\), with \(\partial_J\mathcal R_\epsilon=O(\ell)\) and uniform differentiated bounds on this set.

Use \(s=-\log(\ell/\ell_0)\), with \(\ell=\ell_0e^{-s}\). Then \(\tau_s=\ell/(2F_{\epsilon,Y})\) and \(J_s=-J-b_\epsilon-\mathcal R_\epsilon\). The scalar \(J\) equation is stable in this forward \(s\). Choose a fixed bound \(M\) larger than twice the uniform comparison bounds for \(J\) and \(b_\epsilon\), with a positive margin. For sufficiently small fixed \(\ell_0\), the vector field on \(J=\pm M\) points strictly inward, while \(F_{\epsilon,Y}\) has uniform positive lower bound whenever \(|J|\le M\). The ordinary compact-segment perturbation estimate, followed by shrinking \(\epsilon\), puts the perturbed \(J(\ell_0,A)\) strictly within this interval. The change in \(\tau\) afterward is \(O(\ell_0)\) by integration of \(\tau_s\). Taking the compact positive-time neighborhood with this margin proves existence and uniform bounds for every \(s\ge0\).

The first label derivatives satisfy, with uniformly bounded coefficients,
\[
 (\tau_A)_s=O(\ell)\tau_A+O(\ell^2)J_A,\qquad
 (J_A)_s=-(1+O(\ell))J_A+O(1)\tau_A .
 \tag{C7}
\]
Integrating the damped second equation bounds \(\sup |J_A|\) by a constant times \(1+\sup|\tau_A|\). The first equation then bounds \(\sup|\tau_A|\) by its initial bound plus \(C\ell_0(1+\sup|\tau_A|)\), using \(\int_0^\infty\ell\,ds=\ell_0\). If necessary reduce \(\ell_0\) so that the last term is absorbed. The constants in these estimates are uniform in \(\epsilon\) sufficiently small. Repeated label differentiation has the same linear principal equations and inhomogeneous terms consisting of products of already bounded lower derivatives. Induction yields all fixed-order label bounds on the infinite compactified interval. The \(\tau\) equation in each differentiated system has an integrable right side. Thus \(\tau\) and its label derivatives have limits at \(\ell=0\).

The difference of the perturbed and comparison systems obeys the same stable estimates with additional errors \(O(\epsilon)\) in the \(J\) equation and \(O(\epsilon\ell)\) in the \(\tau\) equation. Indeed all coefficients in (C6) are smoothly close on this compact set, and the initial difference at the fixed \(\ell_0\) is \(O(\epsilon)\). Integrating as in (C7) gives uniform \(O(\epsilon)\) convergence, including each fixed-order label derivative by induction. In view of (C4) the perturbed \(\tau_A\) is bounded above by a negative constant throughout the tail. The comparison and perturbed escape times \(e_\epsilon(A)=\tau_\epsilon(0,A)\) are correspondingly close with all fixed-order label derivatives. All these estimates are for each chosen transverse index \(n\), with constants allowed to depend on it.

For the remaining derivatives, work with \(\ell\partial_\ell=-\partial_s\). The smooth equations (C6), uniform label derivatives, bounded \(J\), and the explicit derivative of \(\sqrt\ell\) show inductively that every fixed number of logarithmic \(\ell\) derivatives of \(J\) and of its label derivatives is bounded. Each positive number of such derivatives of \(\tau\) and its label derivatives is \(O(\ell)\), since \(\tau_s\) has the factor \(\ell\) and a smooth bounded remainder. In particular ordinary derivatives of order \(j\ge1\) of \(\tau\) are \(O(\ell^{1-j})\).

At each fixed scaled time invert \(\tau_\epsilon(\ell,A)\) in the label, obtaining \(A=A_\epsilon(\tau,\ell)\) on the ray tube. The quantitative bound on \(\tau_A\) and implicit differentiation give bounded \(\tau\) derivatives of the inverse label, with \(\partial_\ell A=-\tau_\ell/\tau_A\) strictly negative and of size bounded above and below. Higher \(\ell\) derivatives of this inverse label are \(O(\ell^{1-j})\) for \(j\ge1\), including mixed derivatives in \(\tau\) of any fixed order. This follows by differentiating the inverse identity and inserting the preceding bounds. The same mixed derivative estimates hold for the slope minus the pure outgoing slope, namely
\(\partial_\tau^k\partial_\ell^j(Y-\rho_\epsilon)=O(\ell^{1-j})\) for \(j\ge0\), since \(Y-\rho_\epsilon=\ell J(\ell,A_\epsilon)\). Returning to \(X\), they yield
\[
 |\partial_\tau^k\partial_X^j(Y-\rho_\epsilon)|\le C X^{-2-j},
 \qquad
 |\partial_\tau^k\partial_X^j A_\epsilon|\le C X^{-2-j}
                     \quad (j\ge1).
 \tag{C8}
\]
Coefficients and derivatives on the remaining finite ray segment are bounded by the ordinary ODE perturbation step. These estimates show that the whole initial family defines a single smooth nonintersecting ray tube, with forward escape for every label, and the inverse label extends continuously to the escaping end. For each \(\tau\) this tube uses the surviving labels \(e_\epsilon(A)>\tau\). The time of passage decreases strictly with label at fixed \(X\), so the finite-time position increases strictly with surviving labels.

### Exact longitudinal phase and transported amplitude

The exact scalar phase on the ray tube is defined by
\[
 S(\tau,X(\tau,A))=S_0(A)+
    \int_0^\tau\big(\Xi\,\dot X-P_\epsilon^{\rm eff}\big)(v,X(v,A),\Xi(v,A))\,dv .
\]
Hamilton's equations and variation in the initial label yield \(S_X=\Xi\) at every finite point of this tube. In detail, differentiating the action integral in \(A\) gives the terminal term \(\Xi\,\partial_A X\) minus the initial term \(\Xi(0,A)\), which cancels \(S_0'(A)\). It follows also from the time derivative along the ray that \(S_\tau+P_\epsilon^{\rm eff}(\tau,X,S_X)=0\). All phases are real. Formula (C8) gives \(|\partial_X^j S_X|\le C X^{1-j}\) for every needed order \(j\ge0\). The constants are uniform for small \(\epsilon\).

Choose \(a_0\in C_c^\infty((1,2))\) with \(\int|a_0|^2=1\), and take the scalar amplitude
\[
 \mathcal A(\tau,X)=a_0(A_\epsilon(\tau,X))
                      \sqrt{\partial_X A_\epsilon(\tau,X)} .
 \tag{C9}
\]
This half-density solves \(\mathcal A_\tau+v\mathcal A_X+\tfrac12v_X\mathcal A=0\), with \(v=\partial_\Xi P_\epsilon^{\rm eff}(\tau,X,S_X)\), by differentiation of the initial-label identity. Since \(A_{\epsilon,X}=-2 X^{-3}A_{\epsilon,\ell}\) with \(-A_{\epsilon,\ell}\) bounded above and below, the square-root factor is bounded by \(CX^{-3/2}\). Formula (C8) and differentiation of the smooth initial cutoff show
\[
 |\partial_\tau^k\partial_X^j\mathcal A|\le C_{k,j} X^{-3/2-j}
 \tag{C10}
\]
on the tail, with bounded derivatives on the compact segment. All these bounds concern the absolute amplitude, including zeros of the initial cutoff. The wave is smoothly extended by zero outside the ray tube at each finite position, using the margin in the label interval around the support of \(a_0\). Once \(\tau\ge T_0\) for a fixed \(T_0>\sup_{\epsilon,A} e_\epsilon(A)\), the amplitude is identically zero. At the initial slice its norm is one. This construction is uniform for small positive \(\epsilon\).

### Damping through escape

At real times, the scaled quartic time derivative at fixed canonical coordinates is \(Q_\epsilon=\partial_\tau p_\epsilon=X^4 f_{\epsilon,\tau}\). On this ray tube \(f_{\epsilon,\tau}=\kappa+O(\epsilon)>c_1>0\), since both \(Y\) and \(\tau\) remain bounded. Let \(D(\tau,X)>0\) be the real solution of
\[
 D_\tau+vD_X=Q_\epsilon(\tau,X,S_X),\qquad D(0,X)=1
\]
with the same characteristic labels. Its growth on the tail is determined by the exact formula
\[
 \frac{dD}{d\ell}
   =-\ell^{-2}\frac{f_{\epsilon,\tau}(\tau,Y)}{2F_{\epsilon,Y}(\tau,Y,\ell)} .
\]
The quotient is bounded above and below by positive constants. It follows by integration that \(D\asymp \ell^{-1}=X^2\) on the tail. All fixed-order label and logarithmic derivatives of the quotient are bounded by the compactification bounds. Integration and differentiation give
\((\ell\partial_\ell)^j\partial_A^kD=O(\ell^{-1})\) on the ray tube. After inversion in the label this yields \(\partial_\tau^k\partial_X^jD=O(X^{2-j})\) for fixed orders. On the compact segment \(D\ge1\) and its derivatives are bounded. Thus multiplying the corrected wave by \(\exp(-dD/h)\), where \(d=\delta/h\) is the lower shift in scaled time, exactly cancels the first imaginary pure quartic term \(-idQ_\epsilon\) in the transport equation. The growth \(D\asymp X^2\) gives Gaussian decay at every fixed \(d>0\).

## Transverse oscillator and an inverse-radius transport correction

Use the analytic time of the positive-drift construction. Translate its first threshold to zero and use the fixed critical shear in the second canonical plane from the characteristic construction. Write \(\epsilon=R^{-2/3}\), \(h=\epsilon^2\), \(x=RX\), \(t=h\tau\), and \(\xi_2=R^{1/3}\Xi\). In the scaled equation \(ih\partial_\tau=\mathcal H_\epsilon\) the longitudinal momentum is \(hD_X\). The transverse canonical letters \(U=(q_1,\xi_1)\) retain their ordinary unit commutator.

The real Weyl polynomial is multiplied by \(\epsilon^4\) in this scaled equation. Its exact symbol has the following form, in which \(Y=\Xi/X\):
\[
 \mathcal H_\epsilon(\tau,X,\Xi)
  =X^4 f_\epsilon(\tau,Y)\,1+\epsilon X^2 K_\epsilon(\tau,X,Y)
                   +\epsilon^4 E_\epsilon(\tau).
 \tag{T1}
\]
Here and below the transverse polynomial factors already denote their transverse Weyl operators. The first term comes from the pure second-mode quartic, with
\(f_\epsilon(\tau,Y)=\epsilon^{-2}f(h\tau,\epsilon Y)\). The fixed shear gives \(f(0,0)=f_y(0,0)=0\) and the expansion \(f(t,y)=\kappa t-a y^2+\) higher terms near the repeated direction. The coefficient \(K_\epsilon\) includes the full transverse quadratic and the pure longitudinal quadratic and linear terms,
\[
 \begin{split}
 K_\epsilon(\tau,X,Y)
 &=B(h\tau,\epsilon Y)^w+c_2(h\tau,\epsilon Y)\\
 &\quad+\epsilon^{3/2}X^{-1}
           \bigl(T(h\tau,\epsilon Y)^w+c_1(h\tau,\epsilon Y)\bigr).
 \end{split}
 \tag{T2}
\]
The coefficients in \(B,c_2\) are polynomials of degree at most two in their slope variable. Those of \(T,c_1\) are affine in that variable. The \(B,T\) factors are homogeneous quadratics in the first oscillator. The remaining \(E_\epsilon\) contains the pure first-mode quartic, the transverse quadratic, and the scalar constant, all with bounded smooth coefficients. Formula (T1) follows from the exact block bidegrees of the quartic and cubic and their original Wick-to-Weyl lower terms. In particular the cubic produces the factor \(\epsilon^{5/2}X\) before absorption into \(K_\epsilon\). The fixed shear preserves the block bidegrees and implements exact Weyl covariance, including the original Wick lower coefficients.

On the characteristic packet charts constructed above, \(X\) has a uniform positive lower bound and \(Y\) stays in a fixed compact set. Thus the transverse quadratic in \(K_\epsilon\) stays negative definite for small \(\epsilon\). Its two-dimensional negative Williamson frequency is bounded above and below by positive constants, by the critical projective Hessian. In a fixed transverse Hilbert space let \(\lambda_n(\tau,X,Y)\) denote its \(n\)-th eigenvalue, including the scalar additions in (T2). Fix \(n\). The self-adjoint quadratic \(K_\epsilon\) has orthonormal eigenvectors given by the explicit chirp and dilation of Hermite functions. These choices are smooth in its real coefficients throughout the packet charts and bounded in each fixed Schwartz seminorm. The spectral gaps between the selected \(n\) and the other indices are bounded away from zero uniformly in \(\epsilon,\tau,X,Y\). Factors \(\epsilon X^2\) in (T1) multiply these gaps by \(\epsilon X^2\).

Use the scalar Hamiltonian energy and the exact real phase of the characteristic construction,
\[
 e_\epsilon=X^4 f_\epsilon+\epsilon X^2\lambda_n,\qquad
 S_\tau+e_\epsilon(\tau,X,S_X)=0.
 \tag{T3}
\]
Put \(\Xi=S_X\), and evaluate the coefficients and eigenvectors on this graph. The velocity of the graph is \(v=(e_\epsilon)_\Xi\). In subsequent derivatives \(d_X\) means differentiation along the phase graph at fixed time, including its momentum dependence, and \(D_v=\partial_\tau+v\partial_X\) denotes the material derivative.

The characteristic estimates in the outgoing region give, uniformly on the extended packet of labels,
\[
 Y=\rho(\tau)+O(X^{-2}),\qquad
 d_X^j Y=O(X^{-2-j})\ (j\ge1),\qquad
 v=g(\tau)X^3+O(X),\qquad g>0.
 \tag{T4}
\]
The leading root \(\rho\) and \(g\) are those of \(f_\epsilon\) at the positive escape times. These times lie in a compact interval separated from zero in the scaled time variable, with strict uniform margins for \(g\). Their derivatives are bounded uniformly in \(\epsilon\). Time derivatives of the expansions, and the label derivatives needed below, hold in the compactified chart \((\ell,\text{label})\) with \(\ell=X^{-2}\), as in the characteristic proof. In particular at fixed \(X\), \(Y_\tau=\rho'(\tau)+O(X^{-2})\). Since the momentum argument of the transverse coefficients is \(\epsilon Y\), a large \(\tau\)-derivative of an unscaled moving slope does not occur in (T2).

Let \(\phi(\tau,X)\) be the normalized eigenvector for the selected band evaluated on the graph. We may choose its phase to satisfy
\[
 \langle\phi,d_X\phi\rangle=0
 \tag{T5}
\]
on each connected chart interval at fixed time. Use an extended label smaller than the support of the actual packet as anchor. Its trajectory stays finite during the escape times of the supported packet, by the strictly decreasing escape-time map. Starting with a smooth eigenvector from the quadratic diagonalization, integrate its imaginary scalar connection in \(X\) from that anchor. This gives (T5). The anchor is bounded and smooth throughout the relevant time interval. At large \(X\), the derivative of the original eigenvector is \(O_{\mathcal S}(\epsilon X^{-3}+\epsilon^{3/2}X^{-2})\), where the notation means the bound in every fixed transverse Schwartz seminorm. This follows by differentiating (T2), (T4), and the chirp and dilation formulas. The derivative is integrable in \(X\), including after fixed-time derivatives in the compactified chart. The gauge therefore has a smooth limit at infinity, with bounded label derivatives there.

At infinity the eigenvector expansion in this gauge is
\[
 \phi=\phi_\infty+X^{-1}\phi_1+O_{\mathcal S}(\epsilon X^{-2}),
 \qquad
 \phi_1=O_{\mathcal S}(\epsilon^{3/2}),
 \qquad \langle\phi_\infty,\phi_1\rangle=0 .
 \tag{T6}
\]
The expansion follows by using the analytic dependence of the quadratic eigenvector on the coefficients of (T2) and expanding to first order in \(X^{-1}\). The change in \(Y\) in (T4) contributes only \(O(\epsilon X^{-2})\). The corresponding expansions and bounds hold after \(j\) fixed \(X\)-derivatives, with a further factor \(X^{-j}\), and after fixed time derivatives in this chart. Orthogonality in (T6) follows from (T5) by taking its leading \(X^{-2}\) coefficient. Equivalently, differentiate the normalized eigenvector in the quadratic perturbation with its phase chosen perpendicular to the eigenline. The vector \(\phi_1\) then belongs to a fixed finite Hermite band in the \(\phi_\infty\) oscillator basis. Its material derivative has one growing term,
\[
 D_v\phi=-g(\tau)X\phi_1+O_{\mathcal S}(\epsilon).
 \tag{T7}
\]
Indeed \(D_v(X^{-1})=-vX^{-2}=-gX+O(X^{-1})\); the derivative of the remainder in (T6) contributes \(O(\epsilon)\) by (T4). The time derivatives of \(\phi_\infty,\phi_1\) are respectively \(O(\epsilon)\), \(O(\epsilon^{3/2})\) because their coefficients depend on \(h\tau,\epsilon\rho(\tau)\) and the smooth gauge. On the finite-radius part all material derivatives of \(\phi\) are \(O_{\mathcal S}(\epsilon)\). The growth \(X\phi_1\) in (T7) requires a correction that retains longitudinal transport in its denominator.

### Scalar transport and finite Weyl expansion

Write \(\mathcal H_\epsilon^{(0)}=\mathcal H_\epsilon-\epsilon^4 E_\epsilon\) at the symbol level. On the graph define
\[
 C_\epsilon=(\mathcal H_\epsilon^{(0)})_\Xi-v\,1.
\]
Hellmann–Feynman differentiation gives
\(\langle\phi,(\mathcal H_\epsilon^{(0)})_\Xi\phi\rangle=v\).
The operator \(C_\epsilon\) is a transverse quadratic plus scalar of size \(O(\epsilon^2 X)\) in its coefficients, because differentiation of \(K_\epsilon\) in \(\Xi\) differentiates the slope \(Y\) and adds \(X^{-1}\), as well as the \(\epsilon\) from its physical-slope argument. Its differentiated coefficients satisfy \(d_X^jC_\epsilon=O(\epsilon^2 X^{1-j})\). All statements hold in the finite-radius chart as ordinary bounded coefficient estimates.

Use the scalar connection
\[
 \mathcal B=\langle\phi,\partial_\tau\phi\rangle
                      +i\,\operatorname{Im}
                             \langle\phi,(\mathcal H_\epsilon^{(0)})_\Xi d_X\phi\rangle .
\]
It is purely imaginary. Differentiating
\(\langle\phi,(\mathcal H_\epsilon^{(0)})_\Xi\phi\rangle=v\)
in \(X\) shows that this is the full scalar connection for the first Weyl transport term with the antilinear-first convention. The gauge (T5) eliminates its term proportional to \(v\). Thus \(\mathcal B=O(\epsilon)\) even at escape. In the tail its fixed \(X\)-derivatives and fixed time derivatives are bounded using (T6); for \(j\ge1\) its \(X\)-derivatives are bounded by \(C(\epsilon X^{-2-j}+\epsilon^{3/2}X^{-1-j})\).

Let \(A\) be the scalar half-density amplitude of the characteristic construction, with the additional phase determined by
\[
 (D_v+\tfrac12 d_Xv+\mathcal B)A=0.
 \tag{T8}
\]
For initial smooth label amplitude \(a_0\) supported in a compact subinterval of the extended ray labels, the solution is its transported half-density times \(\exp(-\int\mathcal B\,d\tau)\). The latter has unit modulus. Its derivative bounds can be checked directly in the compactified outgoing chart. Express the tail part of the integral as an integral in \(\ell\) with integrand \(\mathcal B\,\partial_\ell\tau\). Both factors and the label derivatives are uniformly bounded. The \(\ell\)-derivatives of positive order \(j\) have at worst symbol bounds \(O(\ell^{-j})\). Integration to the variable \(\ell\) gives bounded label derivatives and \(\ell\)-derivatives of order \(j\ge1\) bounded by \(O(\ell^{1-j})\). The inverse label chart at fixed \(\tau\) gives the same estimates for its variable-label dependence. In the finite part these are ordinary smooth characteristic integrals. Since the Jacobian of the inverse label map satisfies \(|d_X\,\text{label}|\asymp X^{-3}\) in the tail, the amplitude is bounded, including its cutoff-label derivatives, by
\[
 |d_X^j A|\le C_j X^{-3/2-j},\qquad 0\le j\le4 .
 \tag{T9}
\]
The constants here depend on a fixed finite set of derivatives of \(a_0\); the bounds remain absolute bounds at zeros of the label cutoff. The graph has been extended beyond its support, so extension of the amplitude by zero across its finite-radius label endpoints is smooth.

For an amplitude \(b\) with the transverse Schwartz and longitudinal derivative bounds of (T9), the exact finite longitudinal Weyl expansion is
\[
 \begin{split}
 e^{-iS/h}(\mathcal H_\epsilon-ih\partial_\tau)(e^{iS/h} b)
  &=\bigl[\epsilon X^2(K_\epsilon-\lambda_n)+\epsilon^4E_\epsilon\bigr]b\\
  &\quad-ih\left[\partial_\tau b+
             (\mathcal H_\epsilon^{(0)})_\Xi d_X b+
             \tfrac12 d_X((\mathcal H_\epsilon^{(0)})_\Xi)b\right]
             +O_{\mathcal S}(h^2 X^{-3/2}).
 \end{split}
 \tag{T10}
\]
The eikonal equation (T3) has been used in the first line. To verify the expansion and remainder, a longitudinal monomial \(X^a\Xi^b\) is written in normal differential order by
\[
 \operatorname{Op}_h^w(X^a\Xi^b)
 =\sum_{j=0}^{\min(a,b)}\binom bj(a)_j(-ih/2)^j
                      X^{a-j}(hD_X)^{b-j}.
\]
Conjugate its momentum by the phase, giving \(hD_X+S_X\), then expand by the product rule. The order-zero term is evaluation at \(S_X\). The first-order terms combine to the displayed divergence term and the first derivative of the amplitude. This identity also holds when the transverse operator commutes with the longitudinal letters. On the tail, \(d_X^j S_X=O(X^{1-j})\); each explicit factor of \(h\) in this finite expansion lowers the power of \(X\) multiplying the amplitude by at least two. Indeed a derivative hitting the evaluated momentum replaces \(O(X)\) by \(O(1)\) and removes a momentum factor, while a derivative on the amplitude costs \(X^{-1}\) instead of the removed momentum factor. The normal-order corrections lower the two powers directly. The largest longitudinal monomial degree is four. All terms with at least two powers of \(h\) therefore give the stated \(O(h^2 X^{-3/2})\) bound. The scaled pure longitudinal polynomial coefficients are bounded by the repeated-root conditions at zero time: both the constant slope term and the linear slope coefficient vanish there, so the latter contributes only \(O(\epsilon)\) after scaling. The mixed and cubic coefficients are bounded as well. Thus the remainder estimate is uniform in small \(\epsilon\). The compact part of the chart gives the same bound by smoothness and bounded derivatives.

Apply (T10) first to \(b=A\phi\). By (T8), the scalar projection of its bracket onto \(\phi\) vanishes. In the tail, (T6)–(T7) and the coefficient bounds for \(C_\epsilon\) show that the residual after division by \(h\) is
\[
 i g X A\phi_1+O_{\mathcal S}(\epsilon X^{-3/2}).
 \tag{T11}
\]
For example the remaining transport terms involving \(C_\epsilon\) have bounds from \(C_\epsilon d_X A\), \(C_\epsilon d_X\phi\) and \(d_X C_\epsilon\), using (T9). Their largest size is \(O(\epsilon^2 X^{-3/2})\). The \(\epsilon^4E_\epsilon/h\) term is \(O(\epsilon^2 X^{-3/2})\). At bounded \(X\) all terms in the divided residual are \(O_{\mathcal S}(\epsilon)\).

### Correction retaining longitudinal transport

At infinity let \(K_\infty\) and \(\lambda_\infty\) denote the transverse operator and selected eigenvalue evaluated at \(Y=\rho(\tau)\) and \(X^{-1}=0\). Solve the exact linear equation
\[
 \bigl[\epsilon(K_\infty-\lambda_\infty)+ih g\bigr]\zeta
                         =-ih g\phi_1.
 \tag{T12}
\]
In the transverse oscillator basis this uses the nonzero denominators \(\epsilon(\lambda_m-\lambda_n)+ihg\). The right side is perpendicular to \(\phi_\infty\) by (T6), and is supported in a fixed finite Hermite band. The gap on this complement gives
\[
 \zeta=O_{\mathcal S}(\epsilon^{5/2}),\qquad
 \partial_\tau\zeta=O_{\mathcal S}(\epsilon^{5/2}).
\]
The uniform bound for the time derivative follows by differentiating the finite Hermite coefficients or the resolvent formula in the bounded, strictly separated outgoing-time interval. Use a smooth radial cutoff equal to one sufficiently far in the outgoing tail and zero on the initial finite-radius packet. It can be chosen with tail support occurring only at scaled times separated from zero. Extend \(\zeta\) smoothly in time in a slightly larger such interval if necessary. The corrected real packet is
\[
 w_\epsilon(\tau,X)=e^{iS/h} A(\tau,X)
                        \left[\phi(\tau,X)+X^{-1}\chi_{\rm tail}(X)\zeta(\tau)\right].
 \tag{T13}
\]

Substitute the correction in (T10). In the region where \(\chi_{\rm tail}=1\),
\[
 \begin{split}
 (D_v+\tfrac12 d_Xv)(A X^{-1}\zeta)
 &=A\left[-\mathcal B X^{-1}\zeta+X^{-1}\zeta_\tau
                         -v X^{-2}\zeta\right]\\
 &=-g X A\zeta+O_{\mathcal S}(\epsilon^{5/2}X^{-3/2}).
 \end{split}
\]
The transport term with \(C_\epsilon\) and its derivative has the same or smaller error. Since \(K_\epsilon-K_\infty\) and the eigenvalue difference have bounds \(O(\epsilon X^{-2}+\epsilon^{3/2}X^{-1})\) in the coefficient and eigenvalue norms, the leading divided residual of the correction equals
\[
 X A\bigl[(\epsilon/h)(K_\infty-\lambda_\infty)+ig\bigr]\zeta
\]
up to a remainder bounded by \(C\epsilon X^{-3/2}\) in transverse norm. Equation (T12) makes this exactly the negative of the growing term (T11). The imaginary \(ihg\) in (T12) is the contribution of differentiating \(X^{-1}\) along the outgoing velocity. Retaining this contribution is necessary for square integrability at each fixed \(\epsilon\). The remaining commutator terms from the cutoff have compact longitudinal support and are \(O(\epsilon)\). Applying (T10) to both parts of (T13), we obtain the uniform full residual bound
\[
 \boxed{\displaystyle
 \left\|h^{-1}(\mathcal H_\epsilon-ih\partial_\tau)w_\epsilon(\tau,X)
                     \right\|_{L^2(U_{\rm pos})}
            \le C\epsilon X^{-3/2}.}
 \tag{T14}
\]
All operators act on bounded transverse Schwartz families throughout this calculation. The estimate holds on the finite-radius portion with the same bound by the positive lower bound of \(X\). Its squared radial weight is integrable uniformly to infinity. There is no pointwise assumption on a nonzero lower bound of the label amplitude. Thus (T14) gives the uniform \(L^1_\tau L^2_{X,U_{\rm pos}}\) bound on the entire compact escaping packet.

The initial vector is the uncorrected normalized transverse band times the compact initial label amplitude and real phase. Its norm is the initial half-density norm. Once all the supported labels have escaped, (T13) is identically zero. At every time the packet and its divided combined residual are continuous into the Hilbert space, by their compact-coordinate smoothness at finite radius, their absolute integrable tail bounds, and smooth extension across the support of the label cutoff.

### Positive lower-shift damping

The fixed critical shear and dilation are unitary and time independent, so the lower common shift of the physical analytic generator is precisely the lower common shift of the scaled analytic symbol. Let \(d=\delta/h\) be the shift in scaled time and write \(\omega=d/h\). For each fixed sufficiently small \(\epsilon\), the scaled expression has expansion
\[
 \mathcal H_\epsilon(\tau-id)
  =\mathcal H_\epsilon(\tau)-ih\omega\,\partial_\tau\mathcal H_\epsilon(\tau)
                            +O_\epsilon(\omega^2)
\]
in polynomial coefficients. The pure second-mode homogeneous quartic part of \(\partial_\tau\mathcal H_\epsilon\), evaluated at \(\Xi=S_X\), is the positive quantity \(Q_\epsilon=X^4 f_{\epsilon,\tau}\) of the characteristic construction. In particular \(Q_\epsilon\asymp X^4>0\) on the escaping graph, and its \(X\)-derivatives have the symbol bounds \(O_\epsilon(X^{4-j})\).
 
Use the transported damping \(D_v \mathscr D=Q_\epsilon\) of the characteristic construction, with smooth positive initial values on the compact labels. In the tail \(\mathscr D\asymp X^2\) and \(d_X^j\mathscr D=O_\epsilon(X^{2-j})\) for \(j\le4\). It is bounded and smooth in the compact part. Multiply the entire packet (T13) by \(e^{-\omega\mathscr D}\). The extra scalar derivative in (T10) cancels the term \(-ih\omega Q_\epsilon\) because of the transported damping equation. The remaining parts of \(\partial_\tau\mathcal H_\epsilon\) evaluated at the phase graph have at most two longitudinal powers, including the mixed quartic and cubic terms and all lower Weyl terms. In the first longitudinal derivative term the velocity difference \(C_\epsilon\) has one longitudinal power. The additional derivative of the damping is bounded by \(C_\epsilon\omega X\) in this region. Thus the uncanceled first-shift and this velocity-difference contribution, after division by \(h\), are bounded by a constant at fixed \(\epsilon\) times
\[
                 \omega X^2 e^{-\omega\mathscr D}X^{-3/2}.
\]
The higher shift coefficient error has degree at most four in the longitudinal variables; it is bounded by a constant times \(\omega^2 X^4 e^{-\omega\mathscr D}X^{-3/2}\) after this division. The finite Weyl expansion controls all differentiated amplitudes as in (T10): each derivative of \(e^{-\omega\mathscr D}\) is a derivative of \(\mathscr D\) with an additional factor of \(\omega\), and is bounded by \(C X^{-j}\) times a polynomial in \(\omega X^2\) times the damping. The longitudinal Weyl terms of positive order from the shifted symbol have their corresponding two-power reductions, and hence admit the same type of bound. For the unshifted terms of order two and higher these differentiated amplitudes converge pointwise to the original amplitude derivatives. In the critical scales in (T14) this does not require uniformity in \(\epsilon\) of the shift convergence. For each fixed \(\epsilon\), polynomial factors in \(\omega X^2\) times \(e^{-c_\epsilon\omega X^2}\) are uniformly bounded, and the additional terms tend pointwise to zero. The uniform integrable majorant \(C_\epsilon X^{-3/2}\) therefore proves convergence of the shifted residual divided by \(h\) to the real residual in \(L^1_\tau L^2\) as \(\omega\downarrow0\). The damped packets themselves converge strongly at every time to (T13).

For each positive \(\omega\), the Gaussian tail damping makes the scaled packet and its time derivative Hilbert-valued with the required oscillator graph regularity. At the finite label endpoints smoothness follows from the compactly supported initial packet. The full calculation is thus a valid variation-of-constants source for the existing shifted variational evolution. The characteristic construction and (T14) apply to the real limit after the shift goes to zero. No uniform-in-\(\epsilon\) intermediate shift bound is needed, since the shift limit is taken for each fixed sufficiently large initial physical radius \(R\).

## Consequence for the real weak evolution

Use the corrected transverse packet and residual estimates of the transverse construction. They give a strongly continuous real Hilbert packet \(w_\epsilon(\tau)\), normalized at \(\tau=0\), vanishing for \(\tau\ge T_0\), with a combined residual satisfying
\[
 \int_0^{T_0+1}
 \|h^{-1}(\mathcal H_\epsilon-ih\partial_\tau)w_\epsilon\|\,d\tau\le C_n\epsilon.
 \tag{C11}
\]
At each positive lower shift \(d=\delta/h\), the damped packet \(w_{\epsilon,\delta}\) is Schwartz in the spatial variables. For fixed \(\epsilon\), its residual divided by \(h\), formed with \(\mathcal H_\epsilon(\tau-id)\), converges in \(L^1_\tau\mathcal H\) to the real residual in (C11), and the packets converge in \(C_\tau\mathcal H\). The estimates through escape use (C8)–(C10) and the preceding damping bounds. For each positive shift, the rapid spatial decay gives the oscillator variational scale regularity, including the time derivative. The zero extension after escape is smooth in every finite spatial region, and the uniform Gaussian tail bounds justify its time differentiability into the required scale.

The forced variation identity for the shifted contraction evolution, followed by its real weak boundary limit at fixed ordered pairs, gives for every real scaled target \(\tau\ge T_0\) within the chosen scaled interval
\[
 \|V(h\tau,0)\psi_{R,n}\|\le C_n\epsilon,\qquad
 \psi_{R,n}=\mathcal U_R^{-1}w_\epsilon(0),\quad
 \|\psi_{R,n}\|=1 .
 \tag{C12}
\]
Here \(\mathcal U_R\) denotes the fixed critical shear followed by the unitary longitudinal dilation. The original analytic time has its critical value subtracted and the scalar phase of the drift construction included. To verify the bound, use variation of constants with the residual divided by \(h\) in scaled time. At the target the packet vanishes. The shifted variational propagator is contractive, so its propagation of the initial packet has norm bounded by the time integral of that residual. Taking the weak real limit gives the same inequality by lower semicontinuity. This takes the imaginary shift to zero at fixed \(\epsilon\); the subsequent large-radius limit uses the estimate (C11).

Now fix any original target time \(t>0\) in the drift interval. For sufficiently large \(R\), the positive-length original-time interval \((hT_0,h(T_0+1))\) lies before \(t\). The established ordered composition identity holds for almost every intermediate reading. Select such a middle reading in this interval, and apply contractivity and (C12). This proves \(\|V(t,0)\psi_{R,n}\|\le C_n R^{-2/3}\).

The correction is taken to vanish on the initial compact radius segment, so the initial state (C9) times its normalized transverse oscillator eigenfunction has norm exactly one. Its longitudinal support lies in \([R,2R]\) in the fixed sheared position coordinate. The constant shear preserves position supports. A geometrically increasing sequence \(R_j\) with \(R_{j+1}>2R_j\) therefore gives an orthonormal family \(\psi_{R_j,n}\) with \(\|V(t,0)\psi_{R_j,n}\|\to0\). The transverse quadratic and its correction preserve the parity of the first oscillator, so either parity is obtained by choosing \(n=0\) or \(n=1\). Consequently the positive operator \(1-V(t,0)^*V(t,0)\) has essential norm one and infinite rank in each first-oscillator parity sector. The essential-norm assertion follows by testing on this orthonormal, hence weakly null, sequence. Its essential norm is at most one by contractivity and at least one because every compact operator tends to zero on the sequence while the norm-defect expectations tend to one.

For a precritical source, the previously established incoming unitary endpoint identifies \(V(t,s)=V(t,0)U(0,s)\), where the incoming map is unitary up to the critical time. Its adjoint transports the same orthonormal sequence to that source, preserving its parity and the estimate. Thus the same infinite-rank forward norm defect and essential norm one hold for crossing pairs. This argument uses composition at typical intermediate times and the independently established incoming endpoint identity. The construction gives the forward norm defect without needing composition at every postcritical intermediate time.

## Finite characteristic replay

The accompanying Python script uses mpmath, NumPy and SciPy. It verifies the SHA256 pins of the exact two-standing coefficient producer and the preceding frozen and moving channel scripts. When the directories are separate, supply the paths with the named --two, --channels, and --moving arguments.

For unit model parameters and coupling, the replay reconstructs the complete Weyl polynomial in the original fixed canonical quadratures from the exact cubic and quartic coefficient table, applies the original finite Wick-to-Weyl contractions, and checks it against the independent preceding fixed-chart producer at \(X=0.02746\). It solves the exact scalar repeated-root equations numerically at 85-decimal precision. It obtains the first critical conformal reading approximately \(0.165696632985151\), the physical repeated slope \(6.85418760041556\), and the fixed-shear coefficients \(\kappa\approx0.03572687015\), \(a\approx0.01323880974\). These evaluations use the previously certified first critical root. The formal signs and isolation of this root come from the prior exact threshold and drift certificates.

The replay integrates (C5) in the variable \(-\log(\ell/\ell_{\rm initial})\), including the complete instantaneous eigenvalue of (T2) for \(n=0,1\), with the exact analytic time discount and the fixed threshold shear. It uses five initial labels \(3/4,1,3/2,2,9/4\), \(u_0=1\), and terminates at \(\ell=10^{-6}\). For \(\epsilon=0.00025,0.000125,0.0000625\), the maximum sampled time-of-passage discrepancy from the comparison model is below \(200\epsilon\) and decreases by a factor below \(0.8\) at each halving. For both transverse indices the minimum sampled negative label-time divided-difference margin exceeds \(1.80\) at radii \(\ell=0.1,0.01,0.001,10^{-6}\). The quantity \(|Y-\rho_\epsilon|/\ell\) at the last radius is below \(3.55\) in these samples. These finite numerical checks cover the actual effective ray and the direction of its compactification bounds. The analytic estimates (C6)–(C10) establish the uniform noncaustic flow, and (T10)–(T14) establish the quantum residual and shifted limit.
