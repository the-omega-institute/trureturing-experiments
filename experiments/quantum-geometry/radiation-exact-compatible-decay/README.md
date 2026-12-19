# Compatible decay on the exact infrared radiation background

Use the spatial continuum radiation solution \(a=A\eta\), with the incoming conformal vacuum plus the positive Gaussian velocity spectrum \(f\). Start at a regular sufficiently late time. Let \(t=A\eta^2/2\) be background proper time, \(W(t)=\eta^{-1/2}(u''+2u'/\eta)\), and \(C=24/(\kappa\mathfrak h)\), with \(\mathfrak h=\hbar/(4\pi^2)\) and \(\gamma=\mathfrak h/360\). Here \(u\) is the relative scale factor perturbation and its derivatives are in conformal time. Assume the external source is smooth and compactly supported strictly after the start and its growing projection vanishes. Write its integrated forcing in proper time as \(\widehat G(t)=g_\infty t^{1/4}\) after the source has ended. [Exact infrared constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md) · [Growth projection and compatibility](https://github.com/the-omega-institute/trureturing-experiments/blob/506d8afc5421ec9aa9beb94813c3cddf676b2e67/experiments/quantum-geometry/radiation-matched-growth/README.md)

Write \(s=\sqrt{2q/A}\), and denote by \(D>0\) and \(C_f\) the constants in \(I_f(l)=Dl^2/2+C_f+\gamma/l\) for \(l\ge\eta_0\), where \(I_f\) is the primitive of the added conformal Wick square. Define the following weights on the proper-time axis. In the displayed vector each row gives \(b_j(q)\) in order.
\[
 \begin{pmatrix}b_0(q)\\b_1(q)\\b_2(q)\end{pmatrix}
 =
 -\frac{4(A/2)^{1/4}s^{-1/2}}{A\mathfrak h}
 \begin{pmatrix}
 (2/A)(D/2+\gamma/s^3)\\
 (2/A)^{1/2}(-Ds-3\gamma/(2s^2))\\
 Ds^2/2+C_f+\gamma/s
 \end{pmatrix}.
\]
The moments \(M_j=\int_{t_i}^\infty q^jW(q)\,dq\) and \(B_j=\int_{t_i}^\infty b_j(q)W(q)\,dq\) used below converge absolutely. They obey
\[
 2CM_{1/4}+B_0=0,\qquad -2CM_{3/4}-M_{-5/4}/120+B_1=g_\infty .
 \tag{1}
\]
The first surviving curvature term is
\[
 W(t)=a_{\rm tail}\,t^{-9/4}+O(t^{-11/4}),\qquad
 a_{\rm tail}=-B_2/(2C).
 \tag{2}
\]
There are compact compatible sources with \(B_2\ne0\).

## Decomposing and differentiating the infrared kernel

The additional ordinary kernel in the exact proper-time constraint is
\(-4[I_f(\eta-s)+\gamma G(\eta,s)]/(A\mathfrak h\sqrt{\eta s})\). Expand its polynomial terms and set \(J_*(l)=I_f(l)-Dl^2/2-C_f\). The kernel equals
\[
  t^{3/4}b_0(q)+t^{1/4}b_1(q)+t^{-1/4}b_2(q)+R_f(t,q),\qquad
 R_f=-\frac{4}{A\mathfrak h\sqrt{\eta s}}
       [J_*(\eta-s)-\gamma/\eta+\gamma s^2/(2\eta^3)].
 \tag{3}
\]
The full added kernel and its first \(t\)-derivative vanish at \(t=q\), from \(I_f(l)=O(l^3)\) and \(G=O(l^2/s^3)\). When differentiating its Volterra operator twice, apply the two derivatives to the full kernel before splitting the integrand in (3). This avoids artificial boundary terms from the separated powers.

For \(q\ge t/2\), use \(|J_*^{(j)}(l)|\le C_j(1+l)^{-1-j}\), \(j=0,1,2\), and \(\partial_t(\eta-s)=1/(A\eta)\). The absolute row integral of \(\partial_t^2R_f\) on this region is \(O(t^{-1})\). Indeed the term with \(J_*''\) has kernel bounded by a constant times \(t^{-3/2}(1+l)^{-3}\) and \(dq\) contributes at most a constant times \(\sqrt t\,dl\). The terms with one or zero lag derivatives have row bounds \(O(t^{-3/2})\) and \(O(t^{-2}(1+\log t))\). For \(t\) large and \(q<t/2\), the bracket in (3) is exactly \(\gamma[s/(\eta(\eta-s))+s^2/(2\eta^3)]\). This gives
\[
 |\partial_t^2R_f(t,q)|\le C_1(t^{-13/4}q^{1/4}+t^{-15/4}q^{3/4}).
\]
The analogous undifferentiated bounds are \(O(1+\log t)\) for the absolute recent row and \(C_1(t^{-5/4}q^{1/4}+t^{-7/4}q^{3/4})\) for the old kernel. All estimates are on an interval away from \(q=0\).

## The compatible fixed point and the two cancellations

Use the differentiated inverse of the frozen symbol with the positive pole integrated toward the future. Its kernel \(R\) on the line has mass \(1/C\), first signed moment zero, finite first absolute moment, causal tail \(O(x^{-3})\) at positive \(x\) and an exponentially decreasing tail at negative \(x\). The differentiated vacuum remainder contributes the same dominant logarithmic-time renewal as in the vacuum-reference calculation. Split off a compact part equal to the known early history through a late time \(T\). On the polynomial space with norm \(\sup_{t\ge T}(t/T)^m|W(t)|\), \(3/4<m<1\), the differentiated added kernel has norm \(O(T^{-1/2})\). For the separated terms this follows from \(|b_j(q)|=O(q^{1/2-p_j})\) with \(p_j=3/4,1/4,-1/4\). The \(b_0\) moment is bounded by a constant times \(T^{3/4}\) in that norm, and the other two terms give weighted row bounds \(O(t^{-1/2})\). For the remainder, use the two row estimates above. The compact history gives a differentiated forcing \(O(t^{-5/4})\). Convolution by \(R\) is bounded on this polynomial space. The vacuum bounds give norm at most \(b_m+O(T^{-1})\), \(b_m=\frac38[(5/4-m)^{-1}-(7/4-m)^{-1}]<1\), for the differentiated vacuum fixed point. Adding the infrared term still gives a contraction at large \(T\). In the positive exponential weight of any sufficiently small fixed rate, the infrared differentiated row norm tends to zero as well, by the same differentiated bounds. Uniqueness there identifies this polynomial fixed point with the actual compatible solution. Thus \(W=O(t^{-m})\). [Differentiated inverse and renewal estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/bad12d14d7165ce4c618018a18d4ea0204feb24b/experiments/quantum-geometry/radiation-retarded-compatible-decay/README.md)

On the full incoming interval, write the equation as \(W=\mathcal M W+h\), where
\[
 (\mathcal M W)(t)=\frac{3}{8t}\int_{t_i}^t
          [(q/t)^{1/4}-(q/t)^{3/4}]W(q)\,dq .
\]
In \(x=\log(t/t_i)\), the renewal for \(tW(t)\) has resolvent \((3/16)(1-e^{-x})\). Its two homogeneous powers in proper time are \(t^{-1}\) and \(t^{-2}\). For forcing \(t^{-1-\nu}\) it multiplies this power by \(1-3/[16\nu(1-\nu)]\), which vanishes at \(\nu=1/4,3/4\) and is \(8/5\) at \(\nu=5/4\).

The separated terms in (3), after two derivatives, contribute \(p_j(p_j-1)t^{p_j-2}\int_{t_i}^t b_j W\) inside the convolution by \(-R\). The remaining terms in \(h\) are the vacuum source and lower kernels, the convolution correction \(C R*\mathcal M W-\mathcal M W\), and \(-R\) applied to the differentiated remainder of (3). With \(W=O(t^{-m})\), these estimates give \(h=O(t^{-5/4})\), hence \(W=L_1t^{-1}+O(t^{-5/4})\). Test the original integrated equation against a fixed smooth rescaled test at \(t\asymp T'\to\infty\). The main geometric integral contributes \(16CL_1t/3+o(t)\). The first separated term is \(O(t^{3/4})\), and the other two are \(O(t^{1/2})\). The undifferentiated remainder and finite part are \(o(t)\), by (3) and the rescaled adjoint finite-part test. The source is \(O(t^{1/4})\). Hence \(L_1=0\).

At \(W=O(t^{-5/4})\), the truncated \(b_1\) and \(b_2\) moments are \(O(1+\log t)\) and \(O(t^{1/2})\). The \(b_0\) moment converges with \(O(t^{-1/2})\) tail. The differentiated equation now gives \(h=c_0t^{-5/4}+O(t^{-7/4}(1+\log t))\). The multiplier at \(\nu=1/4\) cancels the first term and gives \(W=O(t^{-7/4}(1+\log t))\) using the exclusion of \(t^{-1}\). At this decay the \(b_1\) moment converges, while the truncated \(b_2\) moment is still \(O(1+\log^2 t)\). Using the same rows and the vacuum estimates gives
\[
 h=c_0t^{-5/4}+c_1t^{-7/4}+O(t^{-9/4}(1+\log^2 t)).
\]
For these two steps, the terms from \(C R*\mathcal M W-\mathcal M W\) use a first-moment estimate with the derivative of the explicit moment formula for \(\mathcal M W\). When evaluating the full coefficients below, use the vanishing first signed moment of \(R\). Its truncated second absolute moment is \(O(1+\log t)\) and the old part of an integrable forcing contributes \(O(t^{-3})\). These facts give an error \(O(t^{-13/4}(1+\log t)+t^{-3})\) when convolving a smooth \(t^{-5/4}\) tail. The same argument applies to smoother powers.

The multiplier at \(\nu=3/4\) cancels the second power, so \(W=L_2t^{-2}+O(t^{-9/4}(1+\log^2 t))\). Returning to the original equation, its \(t^{3/4}\) and \(t^{1/4}\) terms give (1). The truncated separated moments differ from the full moments by contributions of order \(O(t^{-1/2})\) in that equation. The constant from the missing main geometric moments is \(16CL_2/3\). The remaining terms vanish in the same rescaled test. Hence \(L_2=0\).

Now all three separated moments converge. With \(W=O(t^{-9/4}(1+\log^2 t))\), the \(b_j\) truncation errors in the differentiated equation are \(O(t^{-11/4}(1+\log^2 t))\). The differentiated \(R_f\) row estimates give a smaller remainder. The vacuum first lower kernel starts at order \(t^{-11/4}\), and the vacuum third kernel gives only its earlier \(t^{-7/4}\) term up to \(O(t^{-11/4})\). The explicit moments of \(\mathcal M W\) yield an integrable profile with second derivative \(O(t^{-13/4})\). The zero signed first moment again gives \(C R*\mathcal M W-\mathcal M W=O(t^{-3})\). Thus the new term in \(h\) is \(-5B_2t^{-9/4}/(16C)\), from the second derivative of \(t^{-1/4}\). Its renewal multiplier gives \(-B_2/(2C)\). This first gives (2) with a remainder \(O(t^{-11/4}(1+\log^2 t))\). Since this improves the bound to \(W=O(t^{-9/4})\), the same final estimates remove the logarithms.

Using the integral for \(u\) gives the corresponding expansion
\[
 u(t)=\frac{(2/A)^{1/4}}{A}\left[
 M_{1/4}-M_{3/4}t^{-1/2}+a_{\rm tail}t^{-1}+O(t^{-3/2})\right].
\]
The constant is a change of radiation scale and the \(t^{-1/2}\) term shifts the conformal-time origin. The curvature variation satisfies \(\delta R=6V/(A^2\eta^2)\), so (2) gives a \(t^{-3}\) curvature tail when \(a_{\rm tail}\ne0\).

## Compact sources with nonzero coefficient

Prescribe a compact response by combining two smooth nonnegative bumps on late disjoint intervals. Choose coefficients so that its moment against \(2Cq^{1/4}+b_0(q)\) is zero. This weight is positive at late times, and the ratio \(b_2/(2Cq^{1/4}+b_0)\) grows as a nonzero negative multiple of \(\sqrt q\). Choose the intervals to give distinct weighted means of that ratio. The prescribed response then has \(B_2\ne0\). Applying the full integrated operator gives an induced source \(\sigma=(t^{-1/4}\widehat G)'\) whose tail is \(O(t^{-3/2})\) with derivative \(O(t^{-5/2})\), by (3) and cancellation of the \(t^{3/4}\) forcing.

Truncate this induced source after \(L\), with a smooth cutoff ending at \(2L\). The change of integrated forcing is \(O(L^{-1/2}t^{1/4})\); its second derivative is \(O(L^{-1/2}t^{-7/4}+t^{-9/4})\) for \(t\ge L\), and the change vanishes before \(L\). The growing projection tends to zero by the exponential-norm fixed point. Add a vanishing multiple of a fixed compact source with nonzero projection to make the truncated source compatible. The differentiated fixed point implies convergence of the resulting response in the polynomial norm used above. In that norm \(B_0\) and the lower moments are continuous. The first identity in (1) supplies convergence of \(M_{1/4}\). The leading part of \(b_1\) is proportional to \(q^{1/4}\) and its remainder has a controlled moment, so the second identity gives convergence of \(M_{3/4}\). The weight \(b_2\) is a multiple of \(q^{3/4}\) plus lower powers. Hence \(B_2\) converges to the nonzero prescribed value and is nonzero for some compact compatible source.

## Replay

The companion checks the kernel decomposition, differentiated separated powers, renewal multipliers and moment conditions with pinned inputs.

~~~sh
python3 -B ch39-radiation-exact-compatible-decay.py
~~~
