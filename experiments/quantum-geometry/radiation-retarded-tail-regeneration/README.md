# Regeneration of the slow radiation tail at the second feedback step

Work in the homogeneous continuum radiation model \(a_0(\eta)=A\eta\), \(A>0\), with the incoming minimally coupled massless scalar vacuum. Use the retarded trace variation \(\mathcal T[u]\) and fixed Hadamard prescription of the radiation trace calculation. This experiment considers repeated application of that linear matter response in a formal loop expansion of the Einstein equation. The amplitude of the prescribed metric perturbation is first order throughout.

Let \(u\in C_c^\infty((0,\infty))\) and \(V=u''+2u'/\eta\). Write \(D=\partial_\eta^2+2\eta^{-1}\partial_\eta\). Define the first and second feedback corrections \(w_1,w_2\) by
\[
 Dw_1=-\frac{\kappa A^2\eta^2}{6}\mathcal T[u],\qquad
 Dw_2=-\frac{\kappa A^2\eta^2}{6}\mathcal T[w_1],
\]
with zero incoming correction before the pulse. There exist \(u\) satisfying
\[
 \int_0^\infty u(s)s^{-2}ds
   =\int_0^\infty u(s)s^{-6}ds=0,\qquad
 \int_0^\infty u(s)s^{-6}\log s\,ds\ne0 .
 \tag{1}
\]
For such a pulse, \(w_1\) has a nonhomogeneous tail of order \(\eta^{-6}\) or faster. The next correction regenerates a nonzero term of order \(\eta^{-3}\). Its coefficient, after the homogeneous constants \(c_0+c_1/\eta\), is
\[
 \frac{5\kappa^2\hbar^2}{384\pi^4 A^4}\int_0^\infty u(s)s^{-6}\log s\,ds .
 \tag{2}
\]
Here the classical trace is zero and the same fixed gravitational couplings and incoming state are used in the successive responses. The coefficient also holds with a fixed local curvature-squared trace term moved to the feedback side. A full solution of the unexpanded semiclassical system requires separate existence and stability analysis.

## Weighted trace of a pulse

Let \(F=\delta(a^2\langle\phi^2\rangle)\) in the fixed Hadamard prescription, and \(\mathcal K_T\) be its retarded finite part. The \(\eta^2\)-weighted integral of the state-dependent trace is
\[
 \frac{1}{2A^4}\int_0^\infty
    \left(\frac{F''}{\eta^2}-\frac{2F'}{\eta^3}
                       +\frac{2F}{\eta^4}\right)d\eta
 =\frac{1}{A^4}\int_0^\infty F(\eta)\eta^{-4}\,d\eta .
\]
There are no endpoint terms since the incoming variation vanishes and \(F=O(\eta^{-1})\) with its differentiated bounds after a compact pulse. The finite part has weighted integral
\[
 \int_0^\infty \eta^{-4}(\mathcal K_T V)(\eta)d\eta
 =\int_0^\infty V(s)s^{-4}\,[\log(s/T)-11/6]\,ds .
\]
To see this, translate the variable of the retarded term at \(\tau>0\). The translated weight is \((s+\tau)^{-4}\). Its subtraction is \(s^{-4}\mathbf1_{\tau<T}\). The difference is integrable in \(ds\,d\tau/\tau\) since \(V\) has compact support away from zero, the translated difference is \(O(\tau)\) near zero, and the translated weight decays at infinity. In the inner integral rescale \(\tau=s x\). The constant at \(T=s\) is \(-1-1/2-1/3=-11/6\), obtained by putting \(y=1/(1+x)\) in the integral or by integrating differences of adjacent powers.

Adding the local term in \(F\) gives the integrand \(V(s)s^{-4}[\log(\sqrt2 M A s^2)-1]\) after extracting \(\hbar/(8\pi^2)\). The formal adjoint of \(D\) in \(ds\) is \(D^*=\partial_s^2-2s^{-1}\partial_s+2s^{-2}\). Acting on this weight gives \(s^{-6}[30\log(\sqrt2 M A s^2)-52]\).

The local \(\Box_0\delta R/120\) term in \(\mathcal T\) contributes \(-3\int u(s)s^{-6}ds\) in units of \(\hbar/(4\pi^2 A^4)\). Indeed the weighted integral becomes \(-\frac1{20}\int D(V/s^2)ds=-\frac1{10}\int V(s)s^{-4}ds\). The local quadratic curvature invariant contributes \(-\frac7{30}\int u(s)s^{-6}ds\) in the same units, using
\(\int s^{-5}u'\,ds=5\int s^{-6}u\,ds\) and \(\int s^{-4}V\,ds=30\int s^{-6}u\,ds\). Hence the complete identity is
\[
 \int_0^\infty \eta^2\mathcal T[u](\eta)d\eta
  =\frac{\hbar}{8\pi^2 A^4}
       \int_0^\infty \frac{u(s)}{s^6}
         \left[30\log(\sqrt2 M A s^2)-\frac{877}{15}\right]ds .
 \tag{3}
\]
A change of \(M\), or an added local multiple of \(\Box_0\delta R\), changes only the coefficient of \(\int u(s)s^{-6}ds\). Both disappear under (1). The three test weights \(s^{-2},s^{-6},s^{-6}\log s\) are linearly independent on every regular open interval, since multiplying by \(s^6\) gives \(s^4,1,\log s\). The corresponding three linear functionals on compact smooth tests are independent and give a surjection onto \(\mathbb R^3\). This gives pulses satisfying (1).

## Propagation of the regenerated moment

The zeroth moment \(\int V\,ds\) equals \(2\int u(s)s^{-2}ds\) and vanishes under (1). The universal moment cancellations at indices one and two make the first trace tail \(O(\eta^{-10})\). Its asymptotic series can be differentiated. Therefore \(V_1=Dw_1=O(\eta^{-8})\), with each successive time derivative gaining one power. The first Einstein solution has \(w_1=c_0+c_1/\eta+O(\eta^{-6})\) with the same differentiated bounds. However \(V_1\) now has the nonzero integral
\[
 \mu_{1,0}=-\frac{\kappa A^2}{6}\int_0^\infty \eta^2\mathcal T[u](\eta)d\eta
  =-\frac{5\kappa\hbar}{4\pi^2 A^2}\int_0^\infty u(s)s^{-6}\log s\,ds .
\]

The trace formula applies also to \(w_1\) at each finite observation time. It depends only on the past values of \(V_1\) and on the local jets of \(w_1\). One may replace \(w_1\) by a smooth compact truncation identically equal to it through that time. The trace variation and all its inputs on the past then agree. Using the decay of \(V_1\) gives
\[
 (\mathcal K_T V_1)(\eta)=\mu_{1,0}/\eta+O(\eta^{-2})
\]
with differentiated leading term and errors through order two. For example, on the retarded region \(s\le\eta/2\) expand \((\eta-s)^{-1}\) and use the finite first moment of \(V_1\). On \(s>\eta/2\) use \(V_1=O(\eta^{-8})\), except at the upper singular endpoint where the finite-part difference costs \(\tau\,O(\eta^{-9})\) on \(0<\tau<T\). Together these latter regions are at most \(O(\eta^{-8}(1+\log\eta))\). For derivatives, apply the same split with \(V_1^{(j)}\) and expand through order \(j\). Integration by parts gives \(\int s^m V_1^{(j)}ds=0\) for \(m<j\) and \((-1)^j j!\mu_{1,0}\) at \(m=j\). The higher moment bounds needed for the remainder follow from the decay of \(V_1^{(j)}\).

The local \(\log\eta\) factor times \(V_1\) is lower order in \(F[w_1]\). The local geometric trace in \(\mathcal T[w_1]\) is at most \(O(\eta^{-8})\), because \(w_1=O(1)\), \(\eta w_1'=O(\eta^{-1})\) and \(V_1=O(\eta^{-8})\). Thus
\[
 \mathcal T[w_1](\eta)
  =\frac{6\hbar\mu_{1,0}}{16\pi^2 A^4}\eta^{-7}+O(\eta^{-8}).
\]
Integrating \(Dw_2\) yields \(w_2=\widetilde c_0+\widetilde c_1/\eta-\kappa\hbar\mu_{1,0}\eta^{-3}/(96\pi^2 A^2)+O(\eta^{-4})\), giving (2). Both corrections refer to the conformal-time homogeneous Einstein response. The decaying term at order \(\eta^{-3}\) is independent of the two homogeneous constants.

## Replay

The companion verifies the weighted finite-part integral at nine pairs of times and subtraction lengths. Three separated polynomial test pulses check the integrated adjoint. Their linear combination cancels the two ordinary moments and retains a logarithmic moment of approximately \(0.511950155\). The smooth compact test construction in the proof uses the same independent moment functionals.

~~~sh
python3 -B ch39-radiation-retarded-tail-regeneration.py
~~~

[Renormalized retarded radiation trace](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)
