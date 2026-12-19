# Polynomial decay of compatible retarded radiation responses

Use the proper-time equation of the homogeneous retarded radiation model, with zero incoming history and smooth compact external conformal-energy variation. Suppose its growing coefficient \(\mathcal P(S)\) vanishes. Write \(W=\eta^{-1/2}V\) in background proper time \(t=A\eta^2/2\). The source in the proper-time integrated equation is \(\widehat G\), which is a constant times \(t^{1/4}\) after the source has ended. The compatible response of the full variable-coefficient linear equation satisfies
\[
 W(t)=-\frac{3t^{-11/4}}{4C}\int_{t_i}^\infty q^{-1/4}W(q)\,dq+O(t^{-3}),
 \qquad C=\frac{24}{\kappa\mathfrak h}.
\]
The relative scale-factor perturbation has a \(t^{-1/2}\) time-origin term and a physical correction of order at most \(t^{-3/2}\).

## Differentiated equation in a decaying norm

Write the exact proper-time operator as \(\mathcal L_0+\mathcal E\), with frozen symbol \(-D(p)/p^2\), where \(D(p)=p^2\operatorname{Log}(p/\mu)-C\). Split off a smooth compact early history \(g\) identically equal to \(W\) through a late time \(T\) and on a neighborhood after it. The zero-history remainder \(U=W-g\) satisfies
\[
 \mathcal L_0 U+\mathcal E_T U=f,\qquad f=\widehat G-(\mathcal L_0+\mathcal E)g .
\]
Here \(\mathcal E_T\) integrates over \(T\le q\le t\), and \(f\) vanishes near \(T\). The differentiated frozen symbol is \(-D(p)\). Its inverse with the growing pole integrated toward the future has kernel \(R\) on the line, equal to \(-r_{\rm s}(x)\) for \(x>0\) and \(A_*e^{p_*x}\) for \(x<0\). Here \(r_{\rm s}(x)=r(x)-A_*e^{p_*x}\) uses the frozen retarded inverse \(r\) of \(D\). The kernel has a finite absolute first moment, has \(O(x^{-3})\) decay at positive infinity and exponential decay at negative infinity, and has total mass \(1/C\) by evaluating its bilateral transform at \(p=0\). The response equation on the late interval is
\[
 U=R*\bigl(f''-(\mathcal E_T U)''\bigr),
\]
with forcing extended by zero before \(T\) inside this convolution. The compatible causal solution obeys this equation. To see this, use the corresponding advanced formula for the integrated equation, and transfer the two derivatives to its kernel. The initial data of the causal part obey \(r(0)=r'(0)=0\). The bilateral formula gives the same distributional identity, including the sign of the growing pole. In an exponential norm of any fixed rate \(0<a<p_*\) this differentiated fixed point is unique for \(T\) large, since the differentiated remainder has exponentially weighted row norm \(O(T^{-2})\).

For \(0<m<1\) give \(U\) the norm \(\sup_{t\ge T}(t/T)^m|U(t)|\). The dominant differentiated error is
\[
 -\frac{3C}{8t}\int_T^t [(q/t)^{1/4}-(q/t)^{3/4}]U(q)\,dq=-C(\mathcal M U)(t).
\]
In fact the main proper-time error kernel is \(Ct F(q/t)\), with \(F(y)=2y^{1/4}-2y^{3/4}-1+y\). Its first diagonal derivative is zero and \(y^2F''(y)=-\tfrac38(y^{1/4}-y^{3/4})\). The norm of \(\mathcal M\) is at most
\[
 b_m=\frac38\left(\frac1{5/4-m}-\frac1{7/4-m}\right)<1 .
\]
The other two error kernels have the form \(t^{-1}H(q/t)\) with \(H\) smooth through \(1\), \(H(1)=0\), and their scaled second derivatives bounded by a multiple of \(y^{-1/4}+y^{-5/4}\) toward zero. Thus the sum of their differentiated row norms is \(O(T^{-2})\) in the stated polynomial norm. For the \(y^{-5/4}\) term, the bound follows by integrating \(t^{-2}y^{-5/4-m}\) from \(T/t\) to one. The diagonal terms after two derivatives are bounded by \(O(t^{-2})|U(t)|\).

Convolution by \(R\) is bounded in the polynomial norm uniformly for \(T\ge1\). For positive kernel argument \(x\) and \(q=t-x\ge T\) the ratio of weights is \((t/q)^m\le(1+x/T)^m\). For negative argument the ratio is at most one. If \(H_0=\mathcal M U\), the differentiated explicit integral gives \(|H_0'(t)|\le C_m(T/t)^m\|U\|/t\). Its zero extension is continuous at \(T\). Integrating the difference \(H_0(t-x)-H_0(t)\) against \(R(x)\), with the same weight ratio bound along the segment, gives an operator error \(O(T^{-1})\|U\|\); here \(\int |x|(1+|x|)^m |R(x)|dx<\infty\) as \(m<1\). In particular \(C R*\mathcal M=\mathcal M+O(T^{-1})\) in this norm. The differentiated fixed point has operator norm at most \(b_m+O(T^{-1})<1\). Its source belongs to this norm because \(f''=O(t^{-5/4})\), by the compact early history and the explicit kernels. The polynomial solution is also in the positive exponential norm and agrees with the compatible causal solution by uniqueness there. This proves \(W=O(t^{-m})\) for every \(m<1\).

## The logarithmic-time integral and its first cancellation

Fix \(1/2<m<1\). The differentiated equation gives \(U=\mathcal M U+h\) with \(h=O(t^{-5/4})\). In this estimate the difference \(R*\mathcal M U-(\mathcal M U)/C\) is \(O(t^{-m-1})\) pointwise. To check it, split the causal lag at \(t/2\) and use the derivative bound at recent times and all future times. The old-time interval contributes \(O(t^{-3}\int_T^{t/2}q^{-m}dq)=O(t^{-2-m})\), and the missing kernel mass multiplies \(H_0(t)\) by \(O(t^{-2})\). The two other differentiated error rows give \(O(t^{-7/4})+O(t^{-m-2})\) before the convolution. Their slowest term comes from the \(y^{-5/4}\) bound. These bounds remain valid after convolution with \(R\), by the same division of the integral. The compact-history forcing gives the stated order for \(h\).

Put \(x=\log(t/T)\), \(Y(x)=tU(t)\), and \(H_1(x)=t h(t)\). Then \(Y=H_1+m_0*Y\) on \(x\ge0\), with \(m_0(x)=\tfrac38(e^{-x/4}-e^{-3x/4})\). The Laplace transform of its resolvent is \(\widehat m_0/(1-\widehat m_0)=3/[16p(p+1)]\). Consequently
\[
 Y(x)=H_1(x)+\frac3{16}\int_0^x(1-e^{-(x-y)})H_1(y)\,dy .
\]
The bound \(H_1=O(e^{-x/4})\) gives \(W=L/t+O(t^{-5/4})\) at late times.

In the original undifferentiated equation the exact main integral is
\[
 2C\left[t^{3/4}\int_{t_i}^t q^{1/4}W(q)dq
           -t^{1/4}\int_{t_i}^t q^{3/4}W(q)dq\right].
\]
Inserting the preceding asymptotic gives \(16CLt/3+o(t)\). The original finite-part term is \(o(t)\) in a scaled distributional test. More precisely integrate against \(L_0^{-1}\varphi(t/L_0)\) for fixed smooth \(\varphi\) supported in \((1,2)\), and apply the adjoint finite part to the test. For \(q<L_0/2\) its kernel is \(O(L_0^{-1})\) uniformly since the support is separated. For \(L_0/2\le q\le2L_0\), scaling gives an adjoint test bounded by \(O(L_0^{-1}(1+\log L_0))\), and the cutoff-dependent contact shift is also of that order. Since \(W=O(t^{-1})\), the averaged finite-part contribution is \(O(L_0^{-1}(1+\log L_0))\). The other local and smaller integral terms are \(o(L_0)\) in the same average, directly from their coefficients and the decay of \(W\). The source is \(O(L_0^{1/4})\). Dividing by \(L_0\) therefore forces \(L=0\), since the weighted main integral has limit \(16CL\int s\varphi(s)ds/3\). This gives \(W=O(t^{-5/4})\).

## The first surviving decay coefficient

For the rest of the proof use the full incoming interval instead of the auxiliary late cutoff. All moments and kernels below start at \(t_i\). Because the causal solution is compatible, the exponential part removed in the advanced prescription has zero coefficient. Both \(W\) and the integrated forcing \(\widehat G-\mathcal EW\) have zero incoming data. The same distributional differentiation gives \(W=R*(\widehat G''-(\mathcal EW)'')\) on the full interval. The logarithmic-time formula now applies with \(T=t_i\), \(U=W\), and
\[
 h=R*\widehat G''+C R*\mathcal M W-\mathcal M W-R*(\mathcal E_{13}W)'',
\]
where \(\mathcal E_{13}\) consists of the first and third kernels of the proper-time remainder. The constant coefficient \(L/t\) is still zero by the undifferentiated equation. Replace \(R*\mathcal M W\) by \(\mathcal M W/C\) using the first-moment bound above. With \(W=O(t^{-5/4})\), the exact derivative formulas for \(\mathcal M W\) give \(O(t^{-5/4}(1+\log t))\) for its value and \(O(t^{-9/4}(1+\log t))\) for its derivative. Its value is integrable. The recent and old parts of the convolution give respective errors \(O(t^{-9/4}(1+\log t))\) and \(O(t^{-3})\). The source term and \((\mathcal E_{13}W)''\) are both \(O(t^{-7/4})\), and convolution preserves that bound. It follows that \(h=O(t^{-7/4})\). In the logarithmic-time formula use the vanishing of the full integral of \(H_1\) to replace its partial integral by the negative of its tail. This gives \(W=O(t^{-7/4})\).

Let \(M_j(t)=\int_{t_i}^t q^j W(q)dq\), and write \(M_j\) for its limit when the integral converges. The third kernel contributes exactly
\[
 (\mathcal E_3 W)(t)=-t^{1/4}M_{-5/4}(t)/120+t^{-7/4}M_{3/4}(t)/120 .
\]
When \(W=O(t^{-7/4})\), its second derivative is \(t^{-7/4}M_{-5/4}/640+O(t^{-9/4})\). This follows by differentiating the truncated integrals. The endpoint terms of the first derivative cancel. The first kernel and the convolution correction are \(O(t^{-9/4})\) in the equation for \(h\). For the convolution correction the explicit moment formula for \(\mathcal M W\) gives a derivative \(O(t^{-9/4})\) and an integrable value. The convolution of a smooth tail \(b t^{-7/4}\) with \(R\) preserves its leading coefficient divided by \(C\), with error \(O(t^{-9/4})\) by the first absolute moment and \(O(x^{-3})\) tail of \(R(x)\). Thus \(h=b_1t^{-7/4}+O(t^{-9/4})\) for some \(b_1\).

For the input \(h=b_1t^{-1-\nu}\), the logarithmic-time solution has that same power multiplied by \(1-3[1/\nu+1/(1-\nu)]/16\) when \(\nu\ne1\), in addition to the homogeneous powers \(t^{-1}\) and \(t^{-2}\). This follows by integrating the two exponential kernels explicitly. At \(\nu=3/4\) the factor vanishes. The error \(O(t^{-9/4})\) in \(h\) gives only those two homogeneous powers plus \(O(t^{-9/4})\). Hence \(W=L_2 t^{-2}+O(t^{-9/4})\). Both \(M_{1/4}\) and \(M_{3/4}\) now converge. Comparing orders \(t^{3/4}\), \(t^{1/4}\), and \(t^0\) in the undifferentiated equation gives
\[
 M_{1/4}=0,\qquad
 -2C M_{3/4}-M_{-5/4}/120=g_\infty,\qquad L_2=0 ,
\]
where \(\widehat G=g_\infty t^{1/4}\) after the source has ended. The first two powers come from the exact main integral and \(\mathcal E_3\). After they cancel, inserting the \(L_2 t^{-2}\) tail in the two missing main-integral moments gives the constant \(16CL_2/3\). The finite part can again be tested by smooth rescaled averages, now giving \(O(t^{-1}+t^{-2}\log t)\) in such an average. The first remainder kernel contributes \(O(t^{-3/4})\) by direct integration and the remaining terms tend to zero. The constant must therefore vanish.

It follows that \(W=O(t^{-9/4})\). The bilateral kernel \(R\) has first signed moment zero, because the derivative of \(-1/D(p)\) at zero on the imaginary axis is zero and its first absolute moment is finite. The explicit formula for \(\mathcal M W\) gives an integrable value, derivative \(O(t^{-9/4})\), and second derivative \(O(t^{-13/4})\). The endpoint terms in the first derivative cancel, and the second derivative uses \(W\) itself at the endpoint. Taylor expansion of the convolution to first order therefore gives
\[
 R*\mathcal M W-\mathcal M W/C=O(t^{-3}).
\]
Indeed the recent error is \(O(t^{-13/4}(1+\log t))\) since the absolute second kernel moment up to a lag of size \(t\) is \(O(1+\log t)\). The old part contributes \(O(t^{-3})\) by integrability, while the missing mass and first moment multiply the local value and derivative by \(O(t^{-2})\) and \(O(t^{-1})\), respectively.

The first remainder kernel has the form \(t^{-1}H(q/t)\), where \(H(y)=\tfrac12 y^{-1/4}+O(1)\) at zero. Applying \((y\partial_y+1)(y\partial_y+2)\) gives \(\tfrac{21}{32}y^{-1/4}+O(1)\). Its diagonal contribution after differentiating twice is \(O(t^{-2})W(t)\), so
\[
 (\mathcal E_1 W)''=\tfrac{21}{32}M_{-1/4}t^{-11/4}+O(t^{-3}).
\]
The third kernel has the same leading \(t^{-7/4}\) term as before, now with error \(O(t^{-3})\). The source still has only its \(t^{-7/4}\) term after two derivatives, and convolution with \(R\) divides both displayed power coefficients by \(C\) up to \(O(t^{-3})\). For \(t^{-7/4}\) this last estimate uses the zero signed first moment, the truncated second moment bound, and the integrability of the old forcing. The equation for \(h\) then has an additional \(-21 M_{-1/4}t^{-11/4}/(32C)\) term with error \(O(t^{-3})\). The logarithmic-time multiplier at \(\nu=7/4\) is \(8/7\). The homogeneous coefficients remain zero by the existing \(O(t^{-9/4})\) bound. The resulting expansion is
\[
 W(t)=a_{\rm tail}t^{-11/4}+O(t^{-3}),\qquad
 a_{\rm tail}=-\frac{3}{4C}M_{-1/4}.
\]
In particular the curvature variation decays. Inserting this expansion and \(M_{1/4}=0\) into the positive-time integral relating \(u\) and \(W\) gives
\[
 u(t)=\frac{(2/A)^{1/4}}{A}
     \left[-M_{3/4}t^{-1/2}
          +\frac{a_{\rm tail}}{3}t^{-3/2}+O(t^{-7/4})\right].
\]
The term \(t^{-1/2}\) is the \(1/\eta\) time-origin term.

## Compact sources that attain the decay rate

Choose two nonnegative smooth bumps with disjoint, ordered supports in a regular proper-time interval after the incoming time. Combine them with coefficients of opposite sign to obtain a compact function \(W_{\rm c}\) with \(M_{1/4}(W_{\rm c})=0\). The other two moments \(M_{-1/4}(W_{\rm c})\) and \(M_{3/4}(W_{\rm c})\) are both nonzero. Indeed the ratios to the \(q^{1/4}\)-weighted integrals are the weighted averages of \(q^{-1/2}\) and \(q^{1/2}\), respectively, and strict monotonicity separates the averages on the two supports.

Prescribe this response by using \(\widehat G_{\rm c}=(\mathcal L_0+\mathcal E)W_{\rm c}\), and express its source as \(\sigma_{\rm c}(t)=(t^{-1/4}\widehat G_{\rm c}(t))'\). The relation between \(\sigma_{\rm c}\) and \(S(\eta)\) is multiplication by a smooth positive factor and the proper-time change of variable, since \(\widehat G(t)=4\eta^{1/2}\int_{\eta_i}^\eta S(s)ds/\mathfrak h\). Beyond the compact response, the exact integral kernels give \(\widehat G_{\rm c}=g_{\rm c}t^{1/4}+O(t^{-3/4})\), with the corresponding differentiated bounds to every fixed order. The \(t^{3/4}\) term from the main kernel vanishes by the first moment condition. Thus \(\sigma_{\rm c}=O(t^{-2})\) and \(\sigma_{\rm c}'=O(t^{-3})\).

Take a fixed late cutoff time \(T\) large enough for the polynomial and exponential contractions above. Let \(S_*\) be a nonzero compact nonpositive source supported beyond \(T\), chosen in the regime of the positive growth theorem. Its growing coefficient is strictly positive. Truncate \(\sigma_{\rm c}\) after a time \(L>T\) by multiplying it by a smooth function equal to one up to \(L\) and zero after \(2L\). In terms of the original \(S\) this produces a compact source. Its change \(\Delta\widehat G\) is zero up to \(L\) and bounded by \(O(L^{-1}t^{1/4})\) afterward. Its second derivative is
\[
 O(L^{-1}t^{-7/4}+t^{-11/4}),\qquad t\ge L,
\]
because the change in the integrated source is \(O(L^{-1})\), and the source difference and its derivative are \(O(t^{-2})\), \(O(t^{-3})\). This estimate controls the norm of \((\Delta\widehat G)''\) with weight \((t/T)^m\) by \(O(L^{m-11/4})\) for \(m<1\). The change in \(\widehat G\) also tends to zero in the weighted exponential norm at rate \(p_*\). The contraction argument for the growing coefficient on \([T,\infty)\) makes that coefficient continuous in the latter norm for zero earlier history. The same argument applies to \(\widehat G_{\rm c}\), which has polynomial growth and whose compact response has zero coefficient. Consequently the coefficient of the truncated source tends to zero.

Add a multiple of \(S_*\) to the truncated source to set its growing coefficient to zero. That multiple tends to zero. The resulting compact compatible source agrees with the prescribed one before \(T\). The difference between their retarded responses satisfies the differentiated fixed-point equation on \([T,\infty)\). Its second-derivative forcing tends to zero in the polynomial norm, including the vanishing multiple of the fixed correcting source. Hence this response difference tends to zero in that norm. Choosing \(3/4<m<1\) gives convergence of \(M_{-1/4}\) and \(M_{-5/4}\). The relation for \(M_{3/4}\) also gives its convergence, since the coefficient of \(t^{1/4}\) in the integrated forcing converges and the relation holds exactly for the compact prescribed response by the kernel formula. For all sufficiently large truncation times both \(M_{-1/4}\) and \(M_{3/4}\) are therefore nonzero. This proves that compact compatible sources realize the stated curvature tail and the scale-factor correction. After removing the shift of conformal-time origin the latter is of order \(t^{-3/2}\).

## Replay

The companion checks the logarithmic-time resolvent by quadrature, the contraction constants, and the curvature and metric powers in rational arithmetic. [Proper-time response and compatibility condition](https://github.com/the-omega-institute/trureturing-experiments/blob/856ecb890b88af461ce5e5f093369d31f7371c59/experiments/quantum-geometry/radiation-retarded-symbol/README.md)

~~~sh
python3 -B ch39-radiation-retarded-compatible-decay.py
~~~
