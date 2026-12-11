# Radiation-density clock and accumulated proper time in a compatible response

Use the homogeneous linear retarded radiation model with fixed conserved classical radiation normalization \(C_{\rm r}=a^4\rho_{\rm r}\). The unperturbed scale factor is \(A\eta\), with \(A>0\) and background proper time \(t=A\eta^2/2\). Write the varied scale factor as \(A\eta(1+\lambda u)\), and take zero incoming perturbation before \(t_i>0\). Use \(\delta\) to mean the derivative at \(\lambda=0\).

The radiation density specifies the clock
\[
 T=\frac{1}{2A}\sqrt{\frac{C_{\rm r}}{\rho_{\rm r}}}
   =\frac{a^2}{2A}.
\]
It is monotone near each event on the unperturbed expanding solution. Let \(\tau(T)\) be elapsed proper time along the fluid worldline from its incoming slice \(T=t_i\). Define \(\Delta(T)=\delta[\tau(T)-(T-t_i)]\). Let \(\delta H|_T\) denote the change in the physical Hubble rate \(H=\tfrac13\nabla_\mu U^\mu\), evaluated at that fixed density reading. These comparisons use scalar readings on the fluid worldline. They are independent of a coordinate choice for the time of the event.

Put \(V=u''+2u'/\eta\), \(W(t)=\eta^{-1/2}V(\eta)\), \(Q=(2/A)^{1/4}/A\), and \(M_j(T)=\int_{t_i}^T q^j W(q)\,dq\). The exact first-order relations are
\[
 \Delta(T)=Q[M_{5/4}(T)-T M_{1/4}(T)],\qquad
 \delta H|_T=\frac{Q}{2T}M_{1/4}(T).
 \tag{1}
\]
For a compact compatible source, \(M_{1/4}(\infty)=0\), and the solved equation gives
\(W(T)=a_{\rm tail}T^{-11/4}+O(T^{-3})\). Thus
\[
 \begin{aligned}
 \Delta(T)&=Q M_{5/4}(\infty)-\frac{4Q a_{\rm tail}}{3\sqrt T}
                          +O(T^{-3/4}),\\
 \delta H|_T&=-\frac{Q a_{\rm tail}}{3T^{5/2}}+O(T^{-11/4}).
 \end{aligned}
 \tag{2}
\]
In particular a comparison of two times in the outgoing region, both read using the density clock, removes the constant in the first line and retains the predicted power. The scalar curvature variation is also evaluated at fixed \(T\) without an event-shift term, since the background scalar curvature vanishes.

## Eliminating the shift of conformal time

At a fixed coordinate slice, the first variation of \(T\) is \(2tu(t)\). At fixed clock reading the coordinate time therefore varies by \(-2Tu(T)\). Along the fluid line \(d\tau=(1+\lambda u)\,dt\) in the conformal-time parametrization. Since the incoming data vanish, the variation of elapsed time at fixed reading is \(\int_{t_i}^T u(t)dt-2Tu(T)\). Likewise \(H=a'/a^2\), so at the same reading its variation is \((u+\eta u')/(2T)\), with the prime denoting a conformal derivative.

The zero-incoming solution of \(V=u''+2u'/\eta\) gives
\[
 u(t)=Q[M_{1/4}(t)-t^{-1/2}M_{3/4}(t)].
\]
Differentiation yields \(u+2t\,\partial_t u=Q M_{1/4}(t)\), because the endpoint integrands cancel. Consequently \(\Delta'=-Q M_{1/4}\), and \(\Delta(t_i)=0\). Integrating once gives (1). Equivalently, \(dT/d\tau=2TH\) exactly along the fluid line, so \(\Delta'=-2T\delta H|_T\). A homogeneous shift \(u=c/\eta\) has \(u+\eta u'=0\) and therefore produces no outgoing variation of \(H\) at fixed density. Its contribution to the elapsed-time difference between any two outgoing density readings is zero.

When the source is compatible the asymptotic formula for \(W\) gives \(M_{1/4}(T)=-(2/3)a_{\rm tail}T^{-3/2}+O(T^{-7/4})\) and \(M_{5/4}(T)=M_{5/4}(\infty)-2a_{\rm tail}T^{-1/2}+O(T^{-3/4})\). Substitution proves (2). The coefficient \(a_{\rm tail}\) is nonzero for some smooth compact compatible sources by the source construction in the decay calculation.

## A nonzero accumulated time shift from a compact source

The accumulation \(Q M_{5/4}(\infty)\) can also be nonzero. Use the compact prescribed response \(W_{\rm c}\) from two disjoint positive bumps as in the compatible decay proof. Cancel its \(M_{1/4}\) by choosing opposite coefficients. The ratios of the \(M_{5/4}\) to the \(M_{1/4}\) integrals on the separate bumps are distinct by strict monotonicity of \(q\). Consequently \(M_{5/4}(W_{\rm c})\ne0\).

The same source truncation and growing-mode compensation approximate \(W_{\rm c}\) in the weighted norm \(\sup_{t\ge T}(t/T)^{5/2}|W(t)|\) for the difference of responses, at any sufficiently late fixed \(T\) before truncation. Here is the stronger bound needed for that conclusion. Write \(X_m\) for the polynomially weighted sup norm of exponent \(m\) on \([T,\infty)\). After subtracting a fixed smooth late version of its \(b\,t^{-7/4}\) term, the difference in the twice differentiated forcing tends to zero in \(X_{5/2}\), and \(b\) tends to zero. For the truncation at a time \(L>T\), the integrated source change tends to a constant of order \(L^{-1}\). Beyond \(L\), the difference after subtracting this constant is \(O(t^{-1})\), with the first and second derivatives \(O(t^{-2})\) and \(O(t^{-3})\). On \(T\le t\le L\) the correction from subtracting the smooth late tail is \(O(L^{-1}t^{-7/4})\). The residual second-derivative norm is therefore \(O(L^{-1/4})\). The multiple of the fixed compensating source tends to zero and has the same forcing decomposition.

The \(X_m\) contraction in the decay proof, for fixed \(1/2<m<1\), first gives a response difference tending to zero in \(X_m\). Each subsequent bound in that proof is linear in the preceding weighted norm and the forcing norm. Convolution with the stable inverse and the renewal integral upgrades the estimate successively to \(X_{5/4}\), \(X_{7/4}\), and \(X_{9/4}\), after cancelling the \(t^{-1},t^{-2}\) terms by the undifferentiated equation. In \(X_{9/4}\), the remainder from the first and third proper-time kernels after extracting their \(t^{-7/4}\) terms is \(O(t^{-11/4})\), with constant bounded by the norm of the response difference. The convolution correction to the main proper-time kernel is \(O(t^{-3})\) by the first signed moment cancellation. In the renewal formula the remaining \(t^{-7/4}\) input has zero multiplier. The forcing left in \(X_{5/2}\) stays in that space after removing the two homogeneous powers, by the explicit renewal resolvent. This gives convergence in \(X_{5/2}\), including for the truncated forcing whose residual still has a differentiated \(O(t^{-11/4})\) tail.

The moment \(M_{5/4}\) is continuous in \(X_{5/2}\) because the corresponding integrand bound is proportional to \(t^{-5/4}\) on the tail. For all sufficiently late truncations the compact compatible source thus produces nonzero \(M_{5/4}(\infty)\). The same two bumps have nonzero \(M_{-1/4}\), so a compact compatible source can have both a nonzero accumulated shift and the nonzero decaying terms in (2).

## Replay

The companion computes elapsed-time and expansion variations in exact rational arithmetic with a compatible trial profile. The trial checks the clock identities and their decay coefficients. The source construction above proves attainability for the retarded equation. [Compatible decay on the expanding background](https://github.com/the-omega-institute/trureturing-experiments/blob/bad12d14d7165ce4c618018a18d4ea0204feb24b/experiments/quantum-geometry/radiation-retarded-compatible-decay/README.md)

~~~sh
python3 -B ch39-radiation-compatible-clock.py
~~~
