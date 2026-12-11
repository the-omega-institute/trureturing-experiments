# A weight on the source for the growing radiation response

Use the full linear homogeneous radiation equation in background proper time, with the fixed incoming scalar vacuum and vanishing incoming metric data. Write \(W=\eta^{-1/2}V\), \(t=A\eta^2/2\), and denote its integrated forcing by \(\widehat G(t)\). Keep the notation \(p_*,a_*=-p_*^2/D'(p_*)\), \(k_{\rm s}\) and \(\mathcal E\) for the growing pole, its integrated residue, the stable inverse kernel and the proper-time correction of the expanding radiation calculation. Throughout, the source is smooth and compactly supported strictly after the incoming time \(t_i>0\). Introduce the equivalent source
\[
 \sigma(t)=\big(t^{-1/4}\widehat G(t)\big)'.
\]
It equals the original conformal-energy source times a positive smooth factor under the change of time. In particular \(\widehat G(t)=t^{1/4}\int_{t_i}^t\sigma(s)ds\).

There is a source weight \(\omega(s)\), defined directly from the proper-time operator, for which the coefficient of the growing mode is
\[
 \mathcal P(S)=\int_{t_i}^\infty \omega(s)\sigma(s)ds .
\]
The weight is defined on the entire regular incoming interval. Its late expansion is
\[
 \omega(s)=\frac{a_*}{p_*}s^{1/4}e^{-p_*s}
     \left[1+\frac{1/(4p_*)-a_*\Lambda}{s}+O(s^{-2})\right],
 \quad
 \Lambda=\frac{7}{480p_*^2}-\frac{3C}{16p_*^4}.
 \tag{1}
\]
Here \(a_*<0\). A compact source is compatible precisely when this weighted integral vanishes. The weight already accounts for the effect of the varying geometry on the response.

## The adjoint integral equation

Fix a late starting time \(T>t_i\), and consider sources supported after \(T\). Extend the solution and forcing by zero before \(T\). Set \(w(t)=e^{-p_*t}W(t)\), \(f(t)=e^{-p_*t}\widehat G(t)\), and let \(y(t)\) be the normalized effective forcing. The proven causal inverse gives
\[
 w(t)=(K*y)(t),\quad y=f-\mathcal E_*w,\qquad
 K(x)=a_*+e^{-p_* x} k_{\rm s}(x)\quad (x>0).
\]
The kernel of \(\mathcal E_*\) is \(E_*(t,r)=e^{-p_*(t-r)}E(t,r)\) for \(T\le r\le t\), where \(E\) is the exact proper-time remainder. It satisfies the column estimate
\[
 \int_r^\infty |E_*(t,r)|\,dt\le B r^{-2}.
 \tag{2}
\]
For \(r\ge t/2\) this follows by the bound on the near-diagonal kernel by \(t^{-2}\) times a linear plus cubic polynomial of \(t-r\). For \(r<t/2\), the explicit kernels grow at most polynomially in \(t\) on \(r\ge T\ge1\). The exponential in \(t-r\) bounds this part by an exponentially small multiple of a polynomial in \(r\).

The operator \(\mathcal B:y\mapsto\mathcal E_*(K*y)\) on \(L^1([T,\infty))\) has norm at most \(B[|a_*|/T+\|e^{-p_*\cdot}k_{\rm s}\|_1/T^2]\). Indeed the absolute \(t\) integral of its kernel at a source point \(q\) is bounded by \(\int_q^\infty |K(r-q)|Br^{-2}dr\) by Tonelli. For \(T\) sufficiently late the norm is less than one. The inverse gives \(y=(I+\mathcal B)^{-1}f\). This agrees with the effective forcing of the causal solution, which is integrable by the growing amplitude estimates. Equivalently it follows by uniqueness on every finite interval. Define
\[
 \psi=(I+\mathcal B^*)^{-1}1
\]
in \(L^\infty([T,\infty))\), using the integral adjoint under the \(L^1,L^\infty\) pairing. Then
\[
 \mathcal P(S)=a_*\int_T^\infty y(q)dq
              =a_*\int_T^\infty\psi(q)e^{-p_*q}\widehat G(q)dq .
\]
The weight for the source \(\sigma\) is therefore
\[
 \omega(s)=a_*\int_s^\infty\psi(q)e^{-p_*q}q^{1/4}dq,\qquad s\ge T .
 \tag{3}
\]
The exchange of integrals is absolute since \(\sigma\) is compactly supported. For different permissible lower endpoints the corresponding weights agree on their common domain. Indeed the integrals of the two weights against every compact smooth test supported there agree by the uniqueness of the causal response. Formula (3) makes the weights continuous, giving pointwise agreement.

## Sources that start earlier

On \([t_i,\infty)\) use the same kernels and split the effective forcing at \(T\). For \(t\le T\), the restriction \(\mathcal B_{\rm ee}\) is a Volterra operator. The exact remainder kernel \(E_*\) is bounded on the early triangular domain, and \(K\) is locally integrable. The norm of \(\mathcal B_{\rm ee}\) in \(L^1(e^{-b(t-t_i)}dt)\) is bounded by
\[
 \frac{\sup |E_*|}{b}\int_0^{T-t_i} e^{-bx}|K(x)|dx
\]
for \(b>0\), by the column integral and Tonelli. It tends to zero as \(b\to\infty\). On the finite interval this norm is equivalent to ordinary \(L^1\), so \(I+\mathcal B_{\rm ee}\) has a bounded inverse there. The operator from early forcing to the late part is bounded by (2), extended to \(r\ge t_i\) by increasing its constant on the finite regular interval. There is no operator from late forcing to early output. Solve first the early equation and then the late one. This gives a bounded inverse of \(I+\mathcal B\) on the entire \(L^1\) space. Its adjoint on \(1\) defines \(\psi\) in the same way as above for all \(t\ge t_i\). The late restriction of \(\psi\) is the former late solution, as the adjoint depends only on later times. Equation (3) now represents every compact source from the regular incoming time.

## Asymptotic evaluation and a compact source construction

The same column estimate gives \(|\mathcal B^*v(q)|\le B_1 q^{-1}\|v\|_\infty\). Hence \(\psi(q)=1+O(q^{-1})\) using its own equation. If \(v=O(q^{-1})\), the extra factor of \(q^{-1}\) in the inner integral gives \(\mathcal B^*v(q)=O(q^{-2})\). For the constant input \(1\) put \(g(r)=\int_r^\infty E_*(t,r)dt\). The near-diagonal limit of the exact kernel gives
\[
 g(r)=\frac{1}{r^2}\int_0^\infty e^{-p_*x}
         \left(\frac{7x}{480}-\frac{Cx^3}{32}\right)dx+O(r^{-3})
      =\frac{\Lambda}{r^2}+O(r^{-3}).
\]
Indeed for \(0\le x\le r/2\), Taylor expansion of the three exact kernels at \(x/r=0\) gives an error bounded by \(Cr^{-3}(x^2+x^4)\), with a constant allowed to depend on the fixed model parameters. The far interval has the same exponential bound as in (2). The adjoint on \(1\) equals
\[
 (\mathcal B^*1)(q)=\int_q^\infty K(r-q)g(r)dr
                     =a_*\Lambda/q+O(q^{-2}).
\]
Its integrable stable part is \(O(q^{-2})\). Applying the sharper bound to \(\psi-1\) gives \(\psi(q)=1-a_*\Lambda/q+O(q^{-2})\). In (3), substitute \(q=s+x\) and expand \((1+x/s)^{1/4}\) under the exponentially decaying lag measure. Its first two moments are \(1/p_*\) and \(1/p_*^2\). The remainder is bounded by \(Cq^{-2}\), and the exponential weight controls the second-order error after integration. This gives (1).

For nonzero smooth nonnegative sources \(b_1,b_2\) supported in separate sufficiently late time intervals, each \(\int\omega b_j\) is strictly negative. Then \(b_1-\big(\int\omega b_1/\int\omega b_2\big)b_2\) is a nonzero compatible source with compact support. For two copies of a fixed compact pulse shifted to \(s\) and \(s+\Delta\), \(\Delta>0\) fixed, the ratio of the first weight integral to the second is \(e^{p_*\Delta}[1-\Delta/(4s)+O(s^{-2})]\). Apply (1) uniformly on both shifted compact supports. The first relative correction from \(\psi\) cancels in the ratio. It gives the late strength of a compensating pulse using the source measured in proper time.

## Replay

The companion checks the leading column coefficient by quadrature of the exact proper-time remainder. It then verifies the relative correction to the compensation strength for shifted pulse pairs, using the leading adjoint profile as the integration fixture. [Proper-time response and compatibility condition](https://github.com/the-omega-institute/trureturing-experiments/blob/856ecb890b88af461ce5e5f093369d31f7371c59/experiments/quantum-geometry/radiation-retarded-symbol/README.md)

~~~sh
python3 -B ch39-radiation-retarded-source-weight.py
~~~
