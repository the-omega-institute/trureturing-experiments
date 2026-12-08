# Deficiency indices at the three critical radiation quartics

Fix a positive conformal reading of the marked ADM radiation model, and keep one inversion-even standing scalar mode in the regular zero-circulation sector on the flat three-torus. Use the positive linear oscillator and pure degree-four Wick ordering with real nonzero coupling \(\lambda\), so the quartic comes with the factor \(\lambda^2\). The Hamiltonian is autonomous at this reading. Its minimal domain is the finite Hermite span. The three critical values \(X_1<X_2<X_3\) are the positive zeros of the discriminant factor in the open-interval analysis. The deficiency indices at those values are
\[
                  (2,2),\qquad (4,4),\qquad (4,4).
\]
The result concerns the autonomous fourth-degree one-mode truncation. [Open-interval classification and full assumptions](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical-point question](https://github.com/the-omega-institute/trureturing-experiments/issues/2285)

## Transverse sign and Wick ordering

Write \(p_X(y)=-746496F_X(1,y)\) with \(y=W/A\), using the quartic \(F_X\) of the standing-mode Hamiltonian. Its positive leading coefficient rules out a repeated direction with \(A=0\). At each critical value there is one real double root \(r\), since the discriminant vanishes simply. Divide \(p_X\) by its derivative and then the derivative by the quadratic remainder. The last nonzero remainder is linear and its zero gives \(r\). A rational interval evaluation certifies nonvanishing leading coefficients in these divisions, \(p_X''(r)/2>0\) at all three backgrounds, and the signs \(-,+,+\) for the discriminant of the complementary quadratic \(p_X(y)/(y-r)^2\). The quoted decimal values are for orientation.

| Critical \(X\) | Double direction \(W/A\) | Other projective directions |
| --- | --- | --- |
| \(0.109821496730463\) | \(1.356739433220053\) | Complex conjugate pair |
| \(0.112300855513808\) | \(-1.214716354876167\) | Two distinct real directions |
| \(9.324965481903220\) | \(8.502671805123444\) | Two distinct real directions |

Use dimensionless canonical oscillator quadratures \(q,\xi\) with \([q,-i\partial_q]=i\) and free symbol \(\omega(q^2+\xi^2)/2\), \(\omega>0\). Rotate the quadratures to place the double direction at \((1,0)\). The leading symbol then takes the form \(P_4=a q^2\xi^2+bq\xi^3+c\xi^4\), with \(a<0\) because it is a positive multiple of \(F_X\), which has negative second transverse coefficient. Pure Wick quantization of \(P_4\) gives Weyl symbol \(e^{-\Delta/4}P_4\) with \(\Delta=\partial_q^2+\partial_\xi^2\). This follows by normally ordering the exponential in the linear oscillator letters, using their constant commutator and comparing degrees in the parameters. The rotation preserves both \(\Delta\) and the free symbol. Since \((\Delta P_4)(1,0)=2a\), the full Weyl quadratic \(P_2=dq^2+eq\xi+f\xi^2\) satisfies
\[
             d=(\omega-a)/2>0,\qquad
             \eta_\pm=\pm\sqrt{-d/a}.
\]
If needed, apply the metaplectic shear given on symbols by \((q_{\rm old},\xi_{\rm old})=(q+\kappa\xi,\xi)\) **after** Weyl conversion. It leaves \(a,d\) fixed and replaces \(c\) by \(a\kappa^2+b\kappa+c\). Choose \(\kappa\) with nonzero resulting \(c\). The polynomial \(p(y)=P_4(1,y)\) in the new coordinates has a double zero at \(0\) and two simple nonzero zeros.

Metaplectic changes preserve Schwartz space. The finite Hermite span and the compactly supported smooth functions are both dense in Schwartz topology, which implies graph norm density for polynomial differential expressions. Thus the original minimal graph is unitarily equivalent to the minimal graph defined using compactly supported smooth functions in the final coordinates. The constant fourth-derivative coefficient is nonzero. For nonreal \(z\), the adjoint kernel consists of the square-integrable solutions of \((H-z)u=0\), since distributional solutions of this regular ordinary differential equation are smooth.

## Slow and fast asymptotic solutions

Put \(D=-i\partial_q\). As \(q\to+\infty\), a slow branch has phase \(e^{i\eta q}\). The coefficient of \(q^2\) in the residual after substituting \(e^{i\eta q}q^\gamma\) is \(a\eta^2+d\). The coefficient of \(q\) is
\[
       b\eta^3+e\eta-2ia\eta(\gamma+1).
\]
In particular the Weyl term \(a\operatorname{Op}^{\rm W}(q^2\xi^2)=D(aq^2)D-a/2\) supplies both the derivative on the amplitude and the coefficient derivative. With \(\eta=\eta_\pm\), the second coefficient vanishes for
\[
       \gamma=-1-i(b\eta^2+e)/(2a).
\]
The two slow solutions have leading magnitude \(q^{-1}\). For a nonzero simple root \(\zeta\) of \(p\), a fast branch has phase \(e^{i\zeta q^2/2}\) and exponent \(\delta=-3/2-iP_2(1,\zeta)/p'(\zeta)\), by the simple-root expansion for the same Weyl polynomial. A real \(\zeta\) gives magnitude \(q^{-3/2}\). A nonreal conjugate pair gives one exponentially decaying and one growing solution.

To obtain simultaneous asymptotics for the solutions and their derivatives, expand each slow approximation as \(e^{i\eta q}q^\gamma\sum_{j=0}^{m}c_jq^{-j}\), with \(c_0=1\). The \(j\)-th coefficient first enters the residual at order \(q^{1-j}\) through the nonzero multiplier \(2ia\eta j\). For fast approximations use \(e^{i\zeta q^2/2}q^\delta\sum_{j=0}^{m}c_jq^{-2j}\), where the \(j\)-th coefficient first appears at order \(q^{2-2j}\) with multiplier \(2ip'(\zeta)j\). This gives arbitrarily small inverse-power residuals relative to their scalar factors.

Form the columns of the first-order system on \(Y=(u,Du,q^{-1}D^2u,q^{-2}D^3u)\) from these approximations. Divide the slow columns by \(e^{i\eta q}q^\gamma\), and the fast columns by \(e^{i\zeta q^2/2}q^{\delta+1}\). The limits are \((1,\eta,0,0)\) and \((0,\zeta,\zeta^2,\zeta^3)\), giving an invertible basis for all sufficiently large \(q\). The differential equation for the new coordinates is diagonal up to \(O(q^{-M})\) for any chosen \(M\), by taking enough terms of the series. Each diagonal entry is the logarithmic derivative of the scalar factor of its column.

For each target column divide the new coordinates by its scalar factor and solve for the corresponding unit vector plus an error. The integral equation for the error uses the differences of diagonal entries. Integrate backwards from infinity for nonnegative differences of the leading real rates and forwards from a large \(Q\) for strictly negative differences. When the leading real parts agree, also integrate backwards. For the critical cases here the equal-rate pairs are oscillatory. Their real rates are \(-1/q\) for slow columns and \(-1/(2q)\) for fast real columns, so the backwards kernel from \(s\ge q\) is bounded by \((s/q)^{1/2}\). For pairs whose leading real rates differ the chosen kernel decays at least as \(e^{-C|q^2-s^2|}\) for large \(Q\) and some \(C>0\). These kernels acting on \(O(q^{-M})\) give an operator on bounded errors of norm \(O(Q^{1-M})\) for \(M>3/2\). Its fixed point has error \(O(q^{1-M})\). For the forward integrals this follows by splitting at \(s=q/2\) and bounding the earlier part exponentially. Choosing \(M\) large enough and returning to the original variables gives, in particular, \(D^j u=e^{i\eta q}q^\gamma(\eta^j+O(q^{-1}))\) on each slow branch for \(0\le j\le3\). The four solutions are independent because their columns in the transformed system, divided by their own factors, tend to the four distinct unit vectors.

## Boundary form and deficiency

At \(X_1\) the square-integrable subspace at \(+\infty\) has three branches, two slow oscillatory and one fast decaying. Reflection gives the same count at \(-\infty\), since the symbol is invariant under simultaneous negation of \(q,\xi\). The two three-dimensional subspaces of the four-dimensional global solution space intersect in dimension at least two.

In Green's formula the endpoint form, after multiplication by \(i\), is Hermitian. On a pair of slow branches only \(D(aq^2)D\) contributes in the limit. The leading term on \(u_i,u_j\) is \(a(\eta_i+\eta_j)q^2\overline{u_i}u_j\), up to a common orientation sign. For the cross term \(\eta_i+\eta_j=0\), and the subleading remainder tends to zero. The two diagonal limits \(2a\eta_\pm\) have opposite signs. The terms from \(bq\xi^3\) and \(eq\xi\) lose at least one power of \(q\) on these branches. Constant coefficient terms and fast decaying contributions also vanish. Each end gives one positive direction, one negative direction, and a radical from the decaying branch. The difference of the two endpoint forms therefore has positive and negative indices two each. On a nonreal defect space Green's identity gives a definite form proportional to \(\operatorname{Im}(z)\|u\|^2\), bounding its dimension by two. This yields \((2,2)\) at \(X_1\).

At \(X_2,X_3\) the fast directions are real. All four solutions are square integrable at each end for every nonreal \(z\). The global solution space thus gives deficiency indices \((4,4)\) at both values.

## Replay

    python3 -B ch39-radiation-standing-critical.py

The standard-library script uses the adjacent [pinned quartic script](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py). For a standalone copy pass that script's path as the sole argument. Rational Sturm counts verify the three unique positive discriminant roots. Exact rational interval division certifies the signs and excludes a higher-multiplicity projective root. The deficiency count follows from the analytic argument.
