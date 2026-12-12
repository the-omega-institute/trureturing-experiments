# Linear massive Friedmann inverse on the late radiation ray

Use the spatially flat low-curvature anomaly radiation branch and the signed massive out-state energy of the [compact-interval variation](../anomaly-massive-derivative-loss/README.md). In particular the list is gapped, the matched mass and mixed curvature moments hold, and the flat scalar cut is nonnegative and nonzero. Keep the physical-mass fourth-order adiabatic subtraction and the local gravitational couplings fixed. Work on \([T,\infty)\) in conformal time, with \(T\) sufficiently late. The background satisfies \(a(t)=At+O(t^{-3})\) with differentiated bounds. Put \(\mathcal H=a'/a\), \(D=1-2\beta(a'/a^2)^2\), \(C_0=\int \rho_{\rm S}(s)s^{-3}ds>0\), and \(\kappa=8\pi G\).

Write a homogeneous scale-factor variation as \(h=a'u\). Dividing the constraint variation by \(2\mathcal H D/a^3\), then by \(a'\), gives the same differential expression as in the [finite-window problem](../massive-friedmann-window/README.md),
\[
 u'-\epsilon\lambda(t)u'''=g+\epsilon Bu,\qquad
 \lambda=\frac{\kappa\hbar C_0}{2Da^2},\qquad
 0<\lambda_-t^{-2}\le\lambda(t)\le\lambda_+t^{-2}.
\]
Here \(B\) includes the transported exact linear response after subtracting the local third derivative, and the lower terms from differentiating \(a'u\). The new estimate, for \(\sigma>2\), is
\[
 \|Bu\|_{Y_\sigma}\le C_\sigma
 \left(\|t^{\sigma-1}u\|_\infty+
             \|t^\sigma u'\|_\infty+\|t^{\sigma-1}u''\|_\infty\right),
 \qquad \|f\|_{Y_\sigma}=\sup_{t\ge T}t^\sigma|f(t)|.
 \tag{1}
\]
Its constant is independent of \(T\) beyond a fixed late threshold. In the radial integrals the Friedmann normalization is a bounded factor proportional to \(1/(a'D)\) before the final division by \(a'\).

## Estimate for the transported stress

Use \(X=a''/a\), \(\alpha_i=6\xi_i-1\), \(\omega_i^2=k^2+m_i^2a^2\), and \(U_i=m_i^2a^2+\alpha_iX\). Suppress \(i\) within one mode. The future variation of the energy at fixed local metric coefficients has integrand
\[
 2\operatorname{Im}\bigl[M(t,k)v(s,k)^2\bigr]\,
        \bigl(m^2\delta(a^2)(s)+\alpha\delta X(s)\bigr),\qquad s\ge t ,
\]
with
\[
 M=(\bar v')^2+\omega^2\bar v^2+
              \alpha(2\mathcal H\bar v\bar v'-\mathcal H^2\bar v^2).
\]
This follows by projecting the zero-future-data variation onto the two unit-Wronskian modes. The term proportional to the original mode has imaginary coefficient and gives zero energy variation at fixed metric. Use a finite ultraviolet cutoff first.

Write \(N_h=\|t^{\sigma-1}h\|_\infty+\|t^\sigma h'\|_\infty+\|t^{\sigma-1}h''\|_\infty\). Then \(\delta(a^2)=O(N_h s^{2-\sigma})\), \(\delta(a^2)'=O(N_h s^{1-\sigma})\), and \(\delta X=O(N_h s^{-\sigma})\). The out-vacuum frequency recursion gives a real trial \(W\asymp s+k\), a phase \(\Theta'=W\), and a normalized mode and first-jet error of order \((s(s+k))^{-M_0}\) for arbitrarily large \(M_0\). Here the potential has smooth differentiated bounds on the background. The normalized residual integrated from \(s\) to infinity in phase has the stated size by the outgoing sine and cosine estimates. The product error in the displayed kernel is bounded by \(C(t+k)(t(t+k))^{-M_0}/(s+k)\). After integrating in \(s,k\) with the radial factor \(k^2\), its contribution is \(O(N_h t^{6-2M_0-\sigma})\). Take \(M_0\ge5\). [Outgoing frequency recursion](../anomaly-massive-background/README.md#exact-out-state-remainder-and-coefficient)

For the trial mode write \(M=e^{2i\Theta}(M_R+iM_I)\) and \(\Phi=2\int_t^s W(u,k)\,du\). With the phase conventions above,
\[
 M_I=\alpha\mathcal H-\frac{W'}{2W},\qquad
 M_R=\frac{\omega^2-W^2}{2W}+\frac{W'^2}{8W^3}
                        -\frac{\alpha\mathcal H W'}{2W^2}-\frac{\alpha\mathcal H^2}{2W}.
\]
The \(M_I\) term on \(\delta(a^2)\) contains \(\cos\Phi/W(s)\). Integrate it once in \(s\), using \(\partial_s\sin\Phi=2W(s)\cos\Phi\). The lower endpoint vanishes and the upper endpoint vanishes by the decay. The resulting term uses \(|\delta(a^2)'|+s^{-1}|\delta(a^2)|\) and coefficients with one extra inverse \(W(s)\). The \(M_I\) and \(M_R\) terms on \(\delta X\) can be estimated directly.

Use a smooth even cutoff in \(k/t\) with support in \([0,2]\) on the positive axis. In the low block put \(k=tx\), \(L=t^2\log(s/t)\). The rescaled phase \((\Phi(tx)-\Phi(0))/L\) has bounded derivatives in \(x\) on this fixed interval, first derivative of magnitude comparable to \(|x|\), and positive second derivative at zero. For \(\sqrt{k^2+m^2a(u)^2}\) this follows by differentiating under the phase integral, since \(W\asymp u\) there and \(\partial_x W\asymp t^2 x/u\). Frequency corrections have the same derivative bounds with a smaller factor \(O(t^{-4})\), by the recursion in inverse \((u\omega)\) and evenness in \(k\). The regular change of variable \(y=\operatorname{sgn}(x)\sqrt{(\Phi(tx)-\Phi(0))/L}\) near zero reduces the phase to \(Ly^2\) and takes \(x^2\) times a smooth symbol into \(y^2\) times a smooth symbol. At \(|y|\le L^{-1/2}\) the measure contributes \(O(L^{-3/2})\). On dyadic annuli outside this region two radial integrations by parts give a summable series of the same size. The part away from zero is nonstationary. Thus the measure gains \((1+L)^{-3/2}\). After accounting for \(t^3\) from the measure, the respective envelopes for the imaginary \(\delta X\) term, the real term, and the integrated imaginary \(\delta(a^2)\) term are \(Ct^2/s,\ C/s,\ Ct^2/s^2\). They have bounded rescaled derivatives after division by their envelopes. For \(t\le s\le2t\) the decay factor has integral \(O(t^{-1})\). For \(s\ge2t\) it is \(O(t^{-3})\), and the remaining powers are integrable. The total is \(O(N_h t^{-\sigma})\).

Cover the remaining momenta by smooth dyadic annular cutoffs \(k=Kx\) with \(K\ge t\), \(1/2\le x\le2\). The phase's first \(x\)-derivative is bounded below by \(c K^2\log((s+K)/(t+K))\) and its higher derivatives by constant multiples of the same quantity. The trial dispersion follows from the free square-root estimates and corrections smaller by \(O(t^{-4})\) in these derivatives. Integrations by parts have no boundary terms on the cutoffs. At lag \(r=s-t\le K\), the leading radial symbols in the imaginary and real terms are \(\alpha\mathcal H\) and \(-\alpha(X+\mathcal H^2)/(2k)\). Relative to these orders the symbol errors can be bounded by \(C(t/K)^2\) in each fixed number of \(x\) derivatives. The free future mode denominator is \(k\). Its replacement by \(W(s)\) costs \(C(s/K)^2\) in those symbol bounds, and the derivative of \(W(s)^{-2}\) costs \(C K^{-2}(s/K)^2/s\). The signed free products vanish by \(\sum c_i\alpha_i^2=\sum c_i m_i^2\alpha_i=0\) in the corresponding terms. To compare the oscillatory factors, interpolate the phase between \(\Phi\) and \(2kr\), whose derivatives remain comparable to \(Kr\) in this region. The phase difference and its \(x\) derivatives are \(O(Kr(s/K)^2)\). Since \(s\le t+r\), the difference contributes at most \((t/K)^2(1+Kr)^3\) before integrating by parts. Absorb these extra powers by additional radial integrations. The resulting shell bounds are
\[
 C_N (1+Kr)^{-N}
   \left(t,\quad K^{-1},\quad tK^{-1}\right)
\]
for the three terms in the same order as above. Integrating in \(r\) and summing over \(K\ge t\) gives constants of orders \(1,\ t^{-2},\ t^{-1}\), respectively. With the powers of the varied potential, these give \(O(N_h t^{-\sigma})\). On \(r\ge K\) no free-symbol comparison is needed. The three envelopes before radial integrations are \(CK^3/(ts),\ CK^2/(t^2s),\ CK^3/(ts^2)\). Each integration gains \([K^2\log(1+r/K)]^{-1}\). Taking at least two gains and integrating the powers of \(s\) gives a summable bound \(O(N_h t^{-\sigma})\) for \(\sigma>2\). All these estimates hold during removal of an Abel cutoff \(e^{-\delta k}\), whose \(x\) derivatives are uniformly bounded on the shell support.

The remaining explicit metric variation is local. At subtraction degree zero, the variation of \(\omega\) removes \(\delta(\omega^2)/(2\omega)\) from \(\delta(\omega^2)|v|^2\). The radial integral weighted by \(m_i^2c_i\) of the difference \(|v|^2-(2\omega)^{-1}\) is \(O(t^{-2})\): the order-two term is \(\omega^{-3}\) times a polynomial in \((ma/\omega)^2\), with factor \(O(t^{-2})\). Its coefficient at zero momentum ratio is proportional to \(\alpha_iX\), so the potentially logarithmic term cancels by the matched mixed moment. Higher terms are absolutely integrable. For the other degree-two terms, use the bracket \(\mathcal H^2[r_k^2/8-\alpha(r_k+1)/2]/\omega\), \(r_k=(ma/\omega)^2\), and the explicit term \(\alpha\delta\mathcal H((|v|^2)'-2\mathcal H|v|^2)\). The finite radial coefficients are of order at most \(a^2\). The logarithmic and polynomial divergent terms cancel by \(\sum c_i\alpha_i=\sum c_i m_i^2\alpha_i=0\); common logarithms in \(a\) cancel by the same sums. Their variation is bounded by \(C a^2(\mathcal H|\delta\mathcal H|+\mathcal H^2|h/a|)\) plus higher trial orders. The bound is \(O(N_h t^{-\sigma})\). At degree four the bracket is \(\omega^{-3}\) times a polynomial in \(r_k\), with coefficients of types \(\mathcal H^4,\mathcal H^2 X,X^2,\mathcal H X'\). The last yields the third derivative already extracted. The remaining variations are of order at most \(N_h t^{-\sigma-2}\) times \(\omega^{-3}\); the signed logarithmic divergence cancels by the matched moments, and the finite radial terms grow at most logarithmically in \(t\). Varying the overall proper prefactor multiplies the exact decaying background energy. Dividing by the Friedmann and translation factors preserves the resulting bound (1). The product terms from \(h=a'u\) also obey it because \(a'=A+O(t^{-4})\) and its derivatives decay.

## The linear domain and inverse

For smooth symbol directions with \(|h^{(j)}|\le C_j t^{1-\sigma-j}\), the future out modes depend differentiably on the direction and the differentiated, subtracted stress agrees with removal of the ultraviolet cutoff in the displayed estimate. The future mode comparison is integrable since \(\int_t^\infty|\delta U(s)|/(s+k)\,ds<\infty\). For smooth symbol directions one can differentiate the high-order trial frequency and the outgoing Volterra comparison in the parameter, then use the uniform integrated remainder to pass through physical subtraction. For a weighted \(C^2\) direction, the lower-order part of the linear operator is specified by the local terms and the convergent kernel after integrations by parts. It is the locally uniform limit of the response to \(h\,\chi(t/R)\) with smooth compact taper \(\chi\) equal to one near zero. Those cutoffs maintain (1) uniformly and give convergence of the future integrals on each compact observation interval. Local smoothing gives the same limit for \(C^2\) data. The explicit third derivative is included for \(C^3_{\rm loc}\) directions. This definition is a bounded extension of the linear response via local limits with a uniform weighted bound. The differentiability of the nonlinear ultraviolet-removed stress on the whole weighted domain remains a separate condition.

Impose \(u'(T)=0\) and \(u(\infty)=0\). For the principal equation let \(v=u'\), solve \(v-\epsilon\lambda v''=f\) on \([T,R]\) with zero Dirichlet data, and pass to \(R\to\infty\). If \(\epsilon\lambda_+\sigma(\sigma+1)T^{-4}\le 1/2\), the barrier \(t^{-\sigma}\) gives \(\|v\|_{Y_\sigma}\le 2\|f\|_{Y_\sigma}\) by the maximum principle. On compact intervals this bound and the equation give compactness in \(C^1\), and the equation fixes the limiting second derivative. Decay plus the maximum principle give uniqueness on the ray. The equation also gives \(\|t^{\sigma-2}v''\|_\infty\le 3\|f\|_{Y_\sigma}/(\epsilon\lambda_-)\). Taylor's formula on a forward step \(\sqrt{\epsilon\lambda_-}/t\) gives \(\sqrt\epsilon\|t^{\sigma-1}v'\|_\infty\le C\|f\|_{Y_\sigma}\). Integrating \(u=-\int_t^\infty v\) gives an inverse into the complete space with norm
\[
 \|u\|_{X_\epsilon}
   =\|t^{\sigma-1}u\|_\infty+\|t^\sigma u'\|_\infty
                     +\sqrt\epsilon\,\|t^{\sigma-1}u''\|_\infty .
\]
The inverse norm is uniform for late \(T\) and small \(\epsilon>0\). By (1), \(\epsilon B:X_\epsilon\to Y_\sigma\) has norm at most \(C(\epsilon+\sqrt\epsilon)\). Thus the full linear equation has a unique decaying solution for sufficiently small positive \(\epsilon\), with the same bounds up to a factor \(1/(1-C(\epsilon+\sqrt\epsilon))\). The equation also gives \(\|t^{\sigma-2}u'''\|_\infty\le C\epsilon^{-1}\|g\|_{Y_\sigma}\). For the repaired background with \(\rho_{\rm out}=O(a^{-20})\) and its source marked by \(\epsilon\), the normalized forcing lies in \(Y_{16}\) with norm \(O(\epsilon)\). Existence at finite nonlinear coupling needs a bound for differences of the exact stress compatible with this domain.

## Replay

Run the Python 3 companion. It checks the principal barrier and shrinking derivative scale against an explicit reference solution and samples the radial stationary scaling for a smooth test symbol. The replay tests the scalings of the proof and the analytic estimate gives the physical linear response.
