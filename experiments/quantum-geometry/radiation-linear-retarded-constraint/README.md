# A causal solution of the linear radiation constraint with matter feedback

Use the spatially homogeneous and isotropic continuum radiation model \(a_0(\eta)=A\eta\), \(A>0\), with the incoming minimally coupled massless scalar vacuum. Fix \(0<\eta_i<\eta_f<\infty\), the Hadamard scale \(M>0\) and the Einstein coupling \(\kappa>0\). Consider the first variation of the energy-constraint residual about the common background. The renormalized quantum energy varies with the metric perturbation \(u\) according to the retarded energy formula of the radiation trace experiment. Include that linear dependence in the constraint itself. A prescribed external variation \(S\) is in units of \(a_0^4\) times proper energy density. Assume \(S\) is smooth, vanishes for \(\eta\le\eta_i\), and has the conserving isotropic pressure determined by the homogeneous energy conservation law. The classical radiation normalization is fixed. Use zero incoming perturbation.

On each such interval there is a unique smooth retarded response to \(S\). It sets the variation of the conformal energy residual to zero and hence sets the variation of the corresponding weighted trace residual to zero. The argument keeps the full retarded linear matter term on the left side of the problem. Its estimates concern finite intervals away from \(\eta=0\). The background residual and the stability of this response at arbitrarily late times are independent questions.

## An equation for the conformal potential

Write \(\mathfrak h=\hbar/(4\pi^2)\) and \(V=u''+2u'/\eta\). The solution of this definition with zero incoming displacement and velocity is the affine-time integral
\[
 u(\eta)=\int_{\eta_i}^{\eta}(s-s^2/\eta)V(s)\,ds .
\]
Use the causal finite part \(\mathcal K_T\) from the retarded radiation trace and set
\[
 F=\frac{\mathfrak h}{2}\big[\mathcal K_T V+
            (\log(\sqrt2 M A\eta T)+5/6)V\big],\qquad
 Z=F-\frac{\mathfrak h}{10}V .
\]
The varied conformal energy is
\[
 E=-\tfrac12(Z/\eta)'+\frac{\mathfrak h}{60\eta^3}u'.
\]
This is the conserved energy formula with \(f=V/\eta^2\), since \(\eta f'+f=(V/\eta)'\). The linearized radiation constraint is \(6A^2(\eta u)'=\kappa(E+S)\). Integration from the incoming end gives
\[
 \mathcal K_T V+c(\eta)V
   =-\frac{24A^2\eta^2}{\kappa\mathfrak h}u(\eta)
     +\frac{\eta}{15}\int_{\eta_i}^{\eta}\frac{u'(s)}{s^3}\,ds
     +\frac{4\eta}{\mathfrak h}\int_{\eta_i}^{\eta}S(s)\,ds,
 \qquad c(\eta)=\log(\sqrt2 M A\eta T)+19/30 .
 \tag{1}
\]
Call its first two right-side terms \(\mathcal A V\), and the third term \(G\). The first two terms are ordinary Volterra integrals of \(V\) with smooth kernels on the compact regular triangular domain. In particular \(u'(\eta)=\eta^{-2}\int_{\eta_i}^\eta s^2 V(s)\,ds\). The parameter \(T>0\) cancels between \(\mathcal K_T\) and \(c\). To relate the constraint to the spatial equation, let \(\mathcal R\) denote the conserved residual tensor \(G/\kappa-T\), with proper comoving components \(\mathcal R_\rho\), \(\mathcal R_p\) and trace \(\mathcal R_{\rm tr}\). Its homogeneous conservation identity is \((a^4\mathcal R_\rho)'=-a^4\mathcal H\mathcal R_{\rm tr}\). Thus the vanishing of \(\delta(a^4\mathcal R_\rho)\) implies that of \(\delta(a^4\mathcal H\mathcal R_{\rm tr})\). If the background equation is imposed with a conserved compensating source, this implies \(\delta\mathcal R_\rho=\delta\mathcal R_p=0\). For example the compensating source can cancel the background quantum stress and have prescribed conformal-energy variation \(S\), with its trace variation following by conservation. When the background has a nonzero trace residual, \(\delta\mathcal R_{\rm tr}=-(4u+\eta u')\mathcal R_{{\rm tr},0}\) instead. The quantum conservation relation includes the variation of \(a^4\mathcal H\) multiplying the background trace, as in the conserved energy formula used above.

## Inverting the retarded finite part

Set \(x=\eta-\eta_i\), extend incoming quantities by zero to \(x<0\), and use the one-sided Laplace variable \(p\). The causal distribution defining \(\mathcal K_T\) has multiplier \(-\gamma_{\rm E}-\log(Tp)\) in \(\operatorname{Re}p>0\), with the real logarithm on \(p>0\). This follows by integrating \((e^{-p\tau}-\mathbf1_{\tau<T})/\tau\). Put
\[
 J_T(x)=\int_0^\infty
     \frac{e^{-\gamma_{\rm E}v}T^{-v}x^{v-1}}{\Gamma(v)}\,dv
 \quad (x>0).
\]
For real \(p>e^{-\gamma_{\rm E}}/T\), the positive integrand and the Gamma integral give
\[
 \int_0^\infty e^{-px}J_T(x)\,dx
   =\int_0^\infty[e^{-\gamma_{\rm E}}/(Tp)]^v\,dv
   =\frac{1}{\gamma_{\rm E}+\log(Tp)}.
 \tag{2}
\]
In particular \(J_T\) is locally integrable. By uniqueness of the Laplace transform of causal distributions, \(\mathcal K_T J_T=-\delta_0\), where \(\mathcal K_T\) acts by convolution and \(\delta_0\) is the unit mass at zero. The identity holds locally on every finite interval by causality. This is the inverse kernel arising in the classical logarithmic Volterra equation. [Volterra functions and Ramanujan integrals](https://arxiv.org/abs/1610.01491)

Equation (1) is therefore equivalent to
\[
 V=J_T*(cV-\mathcal A V-G).
 \tag{3}
\]
The equivalence for smooth functions flat at the incoming endpoint uses zero extension there and any smooth extension at the outgoing endpoint. A compact cutoff beyond the observation interval makes the Laplace argument legitimate. All operations in (1) and (3) at a given time use only the restriction to its past.

## Existence, smoothness and uniqueness

On \(0\le x\le \eta_f-\eta_i\) give continuous functions the norm \(\|v\|_p=\sup_x e^{-px}|v(x)|\). Multiplication by \(c\) is bounded with norm \(\max|c|\). A smooth Volterra integral kernel bounded by \(B\) gives an operator bound at most \(B/p\) in this norm. Convolution with \(J_T\) gives operator bound \(1/(\gamma_{\rm E}+\log(Tp))\) by (2). For sufficiently large \(p\) their product in (3) has norm strictly below one. The Neumann series gives a unique continuous solution. The norm estimate also bounds differences of solutions for different \(G\) on the same interval. The continuous solution has zero initial value because the right-hand side of (3) is a locally integrable convolution.

For each finite \(m\), use the closed \(C^m\) space with jets of orders zero through \(m\) vanishing at the incoming end. Equip it with the maximum of the weighted sup norms of its derivatives through order \(m\). Convolution commutes with these derivatives because the extension at the incoming end has zero lower jets. Multiplication by \(c\) and \(\mathcal A\) have a finite bound uniform for \(p\ge1\) in this derivative norm. For \(\mathcal A\), differentiating gives integral terms with smooth kernel derivatives and boundary terms containing derivatives of \(V\) of order at most \(m-1\). The vanishing jets make the space invariant under the coefficient operators. The operator in (3) is again a contraction for sufficiently large \(p\), possibly depending on \(m\). The solution on each such space equals the continuous solution by uniqueness. This gives smoothness, flatness at the incoming end, and the original causal finite-part equation. The resulting \(u\) is smooth and has the required vanishing incoming data.

Uniqueness on nested intervals makes the solutions agree on their overlaps. The estimate uses an exponential weight that can grow with the interval. Finite-time causal solvability thus supplies the mean-response operator for this homogeneous model without determining a physical prescription at scales where higher-derivative terms dominate.

## Replay

The companion tests the convolution inverse on three monomials at three times and subtraction lengths. It checks the integrated constraint against its differentiated form in exact rational arithmetic. [Renormalized retarded energy](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

~~~sh
python3 -B ch39-radiation-linear-retarded-constraint.py
~~~
