# Directional high-frequency transfer at the charged radiation endpoint

For each fixed nonzero homogeneous scalar charge, the logarithmic Klein–Gordon endpoint coefficient has a continuous high-frequency profile across longitudinal and transverse wave number scales. The profile uses a single fixed-slice normalization for all directions. The longitudinal and transverse limits are different. At background exponent \(\delta=1/5\), the entire profile has a closed Whittaker formula.

## One conserved-current normalization

Use the expanding homogeneous Einstein–radiation–scalar geometry with positive shear \(S\), Einstein coupling \(\kappa>0\), nonzero scalar charge \(J\), and \(t>0\) the proper-time distance from \(V=0\). Put \(L=\sqrt{S^2+3\kappa J^2/2}\), \(\delta=(1-S/L)/3\), \(\ell=2\delta\) and \(r=1-\delta\), so \(0<\ell<r\). The background satisfies
\[
 V=Lt(1+O(t^{2/3})),\qquad
 b_x=b_0t^{1-\ell}(1+O(t^{2/3})),\qquad
 a=a_0t^\delta(1+O(t^{2/3})),\qquad b_0 a_0^2=L .
\]
The factored coefficients are smooth in \(t^{2/3}\) at zero. [Exact charged homogeneous geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md)

For longitudinal wave number \(k\), transverse magnitude \(K\ge0\), and fixed test mass \(\mu\ge0\), the Klein–Gordon equations are \(\dot\chi=\Pi/V\), \(\dot\Pi=-V\Omega^2\chi\), \(\Omega^2=k^2/b_x^2+K^2/a^2+\mu^2\). On a fixed regular proper-time slice \(t_*>0\), choose data
\[
 \chi_*=(2V_*\Omega_*)^{-1/2},\qquad
                  \Pi_*=-i V_*\Omega_* \chi_*,
\]
where here \(V_*=V(t_*)\) and \(\Omega_*=\Omega(t_*)\). Use the normalized log coordinate
\[
 T(t)=\log t+\int_0^t (L/V(v)-1/v)\,dv,\qquad u=\sqrt L\,\chi .
\]
Then \(u_T=\Pi/\sqrt L\) and \(u_{TT}+w^2u=0\), where \(w=(V/L)\Omega\). The data become \(u_*=(2w_*)^{-1/2}\), \(u_{T,*}=-i w_*u_*\), and \(i(\bar u u_T-\bar u_Tu)=1\). The scalar endpoint data satisfy \(\chi=A+B\log t+o(1)\). [Charged endpoint mode data](https://github.com/the-omega-institute/trureturing-experiments/blob/b6efda98788489512e167a171fd6c7c6141716db/experiments/quantum-geometry/radiation-charged-endpoint-test-field/README.md)

## Uniform transition law

For \(|k|+K>0\), take the unique \(h>0\) such that
\[
   (k/b_0)^2 h^{2\ell}+(K/a_0)^2 h^{2r}=1,\qquad
   \alpha=(k/b_0)^2 h^{2\ell}\in[0,1].
\]
Let \(s=T(t)-T(h)\). As \(|k|+K\to\infty\), \(h\to0\). The model frequency at fixed \(\alpha\) is
\[
                    q_\alpha(s)=\sqrt{\alpha e^{2\ell s}
                                         +(1-\alpha)e^{2rs}}.
\]
For this frequency, select the current-one solution \(u_\alpha\) asymptotic in WKB coefficients at \(s\to+\infty\) to the positive wave
\[
                  (2q_\alpha)^{-1/2}
                             \exp\!\left(-i\int_0^s q_\alpha(v)\,dv\right).
\]
At \(s\to-\infty\), write \(u_\alpha=a_\alpha+b_\alpha s+o(1)\). We show that \(b_\alpha\) is continuous and that, uniformly over high-frequency directions,
\[
                     |B(k,K)|^2=|b_\alpha|^2/L+o(1).
 \tag{1}
\]

For a fixed compact \(s\)-interval, \(t/h\to e^s\), together with the differentiated estimates that follow from the smooth background coefficients. The rescaled \(w(s)^2\) therefore converges to \(q_\alpha(s)^2\) on compact intervals along any sequence for which \(\alpha\) converges. The mass term tends uniformly to zero there. The near-endpoint frequency squared is a sum of nonnegative terms bounded by constants times \((k/b_0)^2t^{2\ell}\), \((K/a_0)^2t^{2r}\) and \(\mu^2 t^2\). The first two also give lower bounds with a uniform positive factor. Since \(T-\log t=O(t^{2/3})\), on the near-endpoint interval \(w^2\le C e^{2\ell s}\) for \(s\le0\), and \(w\ge c e^{\ell s}\) for \(s\ge0\) within that interval. The constants are independent of \(k,K\) in the limit at fixed \(J,\mu\). For \(s\le0\), variation of constants in the free basis \(1,s\) has coefficient norm at most \(C(1+s^2)e^{2\ell s}\). Its tail integral tends to zero uniformly as the matching point tends to \(-\infty\). This proves existence and stability of the affine endpoint coefficients. It also gives \(u_\alpha'=b_\alpha+o(1/(1+|s|))\), so the endpoint current is \(i(\bar a_\alpha b_\alpha-\bar b_\alpha a_\alpha)=1\).

For the future initialization, use the two conjugate unit-current WKB waves for the exact frequency \(w\), with phase integral based at \(s=0\). Their state determinant has constant modulus one. For the trial positive wave \(v=(2w)^{-1/2}\exp(-i\int_0^s w)\), the residual \(v''+w^2 v\) is \(v\,[(w^{-1/2})''/(w^{-1/2})]\). In the WKB basis the transfer coefficient norm is bounded by \(C(|w''|/w^2+|w'|^2/w^3)\). Near the endpoint \(|\partial_T^j w|\le C w\) for \(j\le2\), since each nonnegative frequency-squared term has this relative derivative bound from its smooth factored expression. On the remaining fixed regular time interval the same relative estimates hold, and \(w\ge c_*(|k|+K)\). Thus the integral of the transfer coefficient between \(s=Z>0\) and the fixed observation slice is bounded by
\[
                   C e^{-\ell Z}+O((|k|+K)^{-1})
\]
for sufficiently high frequency. For \(q_\alpha\), the bound \(C e^{-\ell Z}\) holds from \(Z\) to infinity uniformly in \(\alpha\). The slice plane-wave data differ in WKB coefficients from the corresponding positive wave by \(O((|k|+K)^{-1})\) up to an overall phase, from the derivative of the WKB amplitude. These bounds construct the normalized model solution from its future WKB data by an integrable first-order equation, and control its dependence on \(\alpha\).

On any fixed interval between the two matching points ordinary continuous dependence applies to the exact oscillator and the model. One can first compare the WKB coefficients at a fixed \(Z\), then the ordinary state at a fixed interior point, and finally the affine coefficients using the uniformly integrable past tail. In taking \(Z\to\infty\), the model transfer from \(Z\) to any fixed point is uniformly bounded as a map from the WKB coefficient norm by the same integrated residual bound. At the past end the free-basis coefficient maps are uniformly bounded by their integrated estimates. It follows that along every sequence \(\alpha\to\alpha_0\) the normalized log coefficient converges to \(b_{\alpha_0}\) after fixing the overall phase of the slice data relative to the WKB phase. The same matching argument proves continuity of \(b_\alpha\) on the compact interval. Since \(s=\log t-T(h)+O(t^{2/3})\), translation from \(s\) to \(\log t\) only shifts the constant endpoint coefficient, and \(\chi=u/\sqrt L\). Compactness of \([0,1]\) now proves the uniform assertion (1). The current at the endpoint makes \(b_\alpha\ne0\) for every \(\alpha\), and continuity gives positive lower and finite upper bounds for the profile.

At either pure direction the model is \(u''+e^{2\beta s}u=0\), where \(\beta=\ell\) for \(\alpha=1\) and \(\beta=r\) for \(\alpha=0\). Setting \(z=e^{\beta s}/\beta\) gives the order-zero Bessel equation. With the unit-current Hankel solution, its logarithmic coefficient has squared modulus \(\beta/\pi\). Thus the two limits for \(|B|^2\) are \(2\delta/(\pi L)\) and \((1-\delta)/(\pi L)\), respectively. A fixed longitudinal wave number with \(K\to\infty\) has \(\alpha\to0\). The transition occurs at \(|k|\) comparable to \(K^{\ell/r}\) in fixed units. Indeed when \(K>0\),
\[
 \frac{\sqrt\alpha}{(1-\alpha)^{\ell/(2r)}}=
                    (|k|/b_0)(K/a_0)^{-\ell/r}.
\]
[NIST DLMF Bessel limits](https://dlmf.nist.gov/10.7)

## Closed transition at \(\delta=1/5\)

When \(\delta=1/5\), \(r=2\ell=4/5\). For \(0\le\alpha<1\), set
\[
 z=\sqrt{1-\alpha}\,e^{rs}/r,\qquad f=\sqrt{rz}\,u_\alpha,\qquad
 g=\alpha/[r\sqrt{1-\alpha}].
\]
The transformed equation is \(f_{zz}+[1+g/z+1/(4z^2)]f=0\) with unit \(z\)-current. A positive-frequency solution, up to a constant phase, is
\[
                    f(z)=\frac{e^{-\pi g/4}}{\sqrt2}\,
                                      W_{-ig/2,0}(2iz).
\]
The large-\(z\) Whittaker asymptotic is proportional to \(e^{-iz}(2iz)^{-ig/2}\). Its phase derivative agrees to integrable error with the WKB phase of this Coulomb equation. Its modulus and derivative give current one with the displayed coefficient. The small-\(z\) formula
\[
 W_{\nu,0}(w)=-\frac{\sqrt w}{\Gamma(1/2-\nu)}
             \left[\log w+\psi(1/2-\nu)+2\gamma+o(1)\right]
\]
gives \(b_\alpha=-\sqrt r\,e^{-\pi g/4+i\pi/4}/\Gamma(1/2+ig/2)\) up to phase, since \(\log z=rs+\mathrm{const}\). The identity \(|\Gamma(1/2+iy)|^2=\pi/\cosh(\pi y)\) yields the closed law
\[
                  |b_\alpha|^2=\frac{r}{2\pi}
                                     (1+e^{-\pi g}).
\]
It strictly decreases from \(r/\pi\) to \(\ell/\pi\) as \(\alpha\) runs from zero to one. [NIST DLMF Whittaker limits](https://dlmf.nist.gov/13.14) · [Gamma special values](https://dlmf.nist.gov/5.4)

The result gives the leading bare test-field stress ratio per real vacuum mode by multiplying (1) by \(\hbar L^2/J^2\), using the same fixed-slice oscillator prescription. The estimates hold at each fixed nonzero charge. A simultaneous small-charge and high-frequency limit, and a covariantly renormalized continuum stress, remain open.

## Replay

The companion verifies the pinned geometry and finite-mode endpoint sources, checks the matching scales, and integrates the transition oscillator with independently imposed approximate positive WKB data.

~~~sh
python3 -B ch39-radiation-charged-directional-ultraviolet.py
~~~
