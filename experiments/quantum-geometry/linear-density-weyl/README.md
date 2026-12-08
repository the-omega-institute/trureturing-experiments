# Linearized marked density constraints in a continuum Weyl representation

At the homogeneous expanding comoving radiation solution, the metric trace is conjugate to the linearization of the material density. Its Fourier modes give an explicit canonical chart for quantizing every linearized scalar row on the torus. In an adapted Gaussian representation the constraint operators strongly commute. Vacuum-normalized finite-mode averaging has a stable value on cylindrical test states. [Research issue #2029](https://github.com/the-omega-institute/trureturing-experiments/issues/2029) · [Classical positive-density rows](https://github.com/the-omega-institute/trureturing-experiments/pull/2007)

## Linear scalar rows and their conjugates

Use the regular marked pressure chart after full material spatial gauge and before imposing the remaining scalar row. Fix a homogeneous comoving expanding solution with \(\gamma_0\) spatially constant, \(K_{0,ij}=h\,\gamma_{0,ij}\), and \(h>0\). Let \(D_0>0\) be the prescribed material density. Write \(H^{D_0}_{\rm red}\) for the scalar row at that profile and \(\mathcal E\) for the local material Legendre density. At the background \(P=0\), the derivative \(h_D=\partial_D\mathcal E\big|_0\) is the positive spatial constant \((1+w)m_0/D_0\), with \(w=1/3\) for radiation.

For fixed smooth real tests define the linear observables on the tangent phase space
\[
L[f]=\delta\!\int_\Sigma f(D_*-D_0),\qquad
Q[g]=\frac13\int_\Sigma g\,\gamma_0^{ij}\delta\gamma_{ij}.
\]
The pointwise root equation gives \(L[f]=-\delta H_{\rm red}^{D_0}[f/h_D]\). In varying the metric momentum, the substituted pressure term has no linear derivative at zero spatial momentum. Indeed it is smooth in the squared spatial momentum norm, whose first variation at zero vanishes. The other scalar row has \(\delta H_{\rm other}[N]/\delta\pi_\gamma^{ij}=2NK_{ij}\). Thus the trace and density row have canonical bracket
\[
\{Q[g],L[f]\}_{\rm lin}
=-\frac{2h}{h_D}\int_\Sigma gf .
\]
The \(L\)'s commute by linearizing the strong bracket of the density constraints, since the bracket of linear observables is the bracket of their differentials at the background. The \(Q\)'s commute because they depend only on metric configurations. The constant Fourier test has the same nonzero conjugate pairing as every other mode. [Regular parent chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Parent momentum and scalar brackets](https://github.com/the-omega-institute/trureturing-experiments/pull/2030)

Let \(e_j\) be a real orthonormal Fourier basis for the coordinate measure, including the constant mode. Set \(\kappa=-2h/h_D\), \(Q_j=Q[e_j]\), and \(P_j=L[e_j]/\kappa\). Write the original trace momentum \(T_j=\int e_j\gamma_{0,ij}\delta\pi_\gamma^{ij}\), so \(\{Q_i,T_j\}=\delta_{ij}\). The normalized row \(P_j\) is \(T_j+R_j\), where \(R_j\) is independent of every trace momentum. For each coordinate or momentum \(z\) from the original complementary canonical variables, use
\[
z^\perp=z-\sum_j\{z,P_j\}_{\rm lin}Q_j .
\]
Because \(\{z,Q_j\}=0\), these variables commute with \(Q_j,P_j\) and retain their original mutual canonical brackets. The inverse is triangular, recovering \(z\) by adding its fixed \(Q\) coefficients and then \(T_j=P_j-R_j\). The terms are local finite-order linear differential operators with constant coefficients at the homogeneous background. In real Fourier coordinates they preserve each frequency block and have at most polynomial growth in the wave number, including for the inverse. The formulas therefore act on Schwartz Fourier sequences, which represent smooth test data, with no restriction to a finite set of modes.

## A regular Weyl representation and commuting rows

Choose an oscillator Gaussian for each canonical pair of this chart. For a constraint pair use its momentum representation with \(P_j\) multiplication by \(p_j\), \(Q_j=i\hbar\partial_{p_j}\), and ground wave function \(g_0(p)=(\pi\hbar)^{-1/4}\exp[-p^2/(2\hbar)]\). The constraint Hilbert space is the product relative to this reference vector, equivalently \(L^2\) of the product of the one-mode Gaussian probability measures after division by the ground wave functions. Choose the analogous product Fock representation for the complementary pairs.

For square-summable real coefficients \(u_j,v_j\), the finite products of \(\exp[i(u_jQ_j+v_jP_j)]\) converge strongly. On cylindrical vectors the norm square of a tail product minus the identity is controlled by its overlap on the Gaussian tail, with factor \(\exp[-\hbar\sum_{\rm tail}(u_j^2+v_j^2)/4]\). The same estimate applies to the inverse products. This gives regular Weyl unitaries on all smooth tests, whose Weyl phases converge by Cauchy–Schwarz. Every \(L[f]\) is multiplication by the Gaussian sum \(\kappa\sum_j f_j p_j\), with \(f_j=\int f e_j\). The sum converges in the Gaussian \(L^2\) space for each smooth \(f\). Its spectral projections are multiplication operators. The self-adjoint linear rows therefore commute strongly, including for tests with infinitely many nonzero Fourier coefficients.

## Stable finite-mode averaging

Use the dense domain of finite sums of cylindrical constraint wave functions with Schwartz dependence in finitely many pairs, tensored with a dense domain in the complement Hilbert space. On untouched constraints take the reference \(g_0\). For a finite set \(I\) of rows, average the unitary group \(\exp(i\sum_{j\in I}s_jP_j)\) with the Fourier distribution \(ds/(2\pi)^{|I|}\), or use normalized Gaussian spectral kernels \((2\pi\epsilon)^{-|I|/2}\exp(-|p_I|^2/(2\epsilon))\). Take \(\epsilon\downarrow0\) at fixed \(I\) before enlarging the set of modes. This evaluates the momentum variables in \(I\) at zero. Divide the result by \(\prod_{j\in I}|g_0(0)|^2\). The normalization refers to the \(P_j\) generators, which differ from \(L[e_j]\) by the same nonzero scalar.

For a tensor whose constraint support is contained in a finite set \(F\), define its remaining complement amplitude by evaluating its finite constraint wave function at zero and dividing by \(g_0(0)^{|F|}\). Enlarging \(F\) multiplies numerator and denominator by the same reference factor. For two cylindrical tensors, as soon as \(I\) contains both supports, their averaged form is exactly the inner product of their two complement amplitudes. Averaging additional vacuum rows contributes one. Every sequence of finite Fourier sets that eventually contains each fixed finite support gives the same stabilized form on this domain. Its null quotient and completion is the chosen complementary Fock space, since tensoring a complement vector with the full constraint vacuum realizes that vector as its amplitude. This construction uses the adapted representation and the fixed background slice. The nonlinear constraint operators and an interacting physical evolution remain open. [Single-constraint spectral averaging](https://arxiv.org/abs/gr-qc/9508015)

## Replay

    python3 -B ch39-linear-density-weyl.py

The exact rational replay checks the complementary symplectic brackets with nonzero mixed coefficients and the stable normalized amplitude for cylindrical seeds containing a vacuum tail.
