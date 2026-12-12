# Nonlinear homogeneous Friedmann constraint with exact massive out modes

Take the smooth expanding low-curvature flat radiation branch \(a_0\) with \(H_0^2-\beta H_0^4=A^2/a_0^4\) and fixed positive \(A,\beta\). Add the finite signed gapped list constructed by the [curvature midpoint retuning](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils), with massive weight \(\epsilon>0\). The underlying list has both nonnegative flat cuts and the matched moments of the [energy variation](../anomaly-massive-derivative-loss/README.md). Fix physical-mass fourth-order adiabatic subtraction, the conformal anomaly sector, and the local gravitational couplings. On the background the signed massive energy is \(O(a_0^{-20})\).

For all sufficiently late \(T\) and sufficiently small positive \(\epsilon\), there is a locally unique \(C^3\) scale factor \(a=a_0+a_0' u\), \(t\ge T\) in conformal time, satisfying
\[
 H^2-\beta H^4-A^2/a^4=\frac{\kappa\epsilon}{3}\rho_{\rm out}[a],
 \qquad H=a'/a^2,\quad \kappa=8\pi G .
\]
It has \(u'(T)=0\), \(u(\infty)=0\), and \(a,a'>0\). The energy is the ultraviolet limit of the physically subtracted exact out modes on \(a\). Conservation determines the pressure as a distribution, represented by a \(C^1\) function on the solution. In particular, this construction solves the homogeneous energy constraint at finite matter weight. The stated regularity leaves the smooth Hadamard spacetime problem open.

## Norm and exact outgoing basis

Use \(\sigma=16\). The stress estimate below holds for any fixed \(\sigma>4\). For \(h=a-a_0\), let
\[
 N(h)=\|t^{\sigma-1}h\|_\infty+\|t^\sigma h'\|_\infty+
         \|t^{\sigma-1}h''\|_\infty+\|t^{\sigma-2}h'''\|_\infty .
\]
For each species, put \(\alpha=6\xi-1\), \(U=m^2a^2+\alpha a''/a\), and \(q=U-U_0\). On a bounded \(N\)-ball and for sufficiently late \(T\), \(a,a'\) stay positive. The smooth maps of the local metric jets give \(q=O(N(h)t^{2-\sigma})\), \(q'=O(N(h)t^{1-\sigma})\). Their differences obey the corresponding bounds with \(N(h_1-h_2)\). The remainder after linearization obeys two-profile bounds with weights \(t^{2-2\sigma},t^{1-2\sigma}\) and factor \([N(h_1)+N(h_2)]N(h_1-h_2)\). This follows by expanding \(a^2\), \(a''/a\), and their first derivatives in the scalar jet variables.

Let \(v_0\) be the unit-Wronskian out mode on the background, \(W_0=(2|v_0|^2)^{-1}\), \(B_0=W_0'/(2W_0)\) and \(W=(W_0^2+q)^{1/2}\). Set \(\theta' = W\) with the future phase matched to \(v_0\); \(\int_t^\infty |W-W_0|<\infty\) for each momentum. The Wronskian gives the exact background phase derivative \(W_0\). Thus the perturbed oscillator for \(y\), with \(z=y'+B_0 y\), is \(y'=z-B_0y,\ z'=B_0z-W^2y\). Write
\[
 y=(2W)^{-1/2}(A_k e^{-i\theta}+B_k e^{i\theta}),\qquad
 z=-i(W/2)^{1/2}(A_k e^{-i\theta}-B_k e^{i\theta}).
\]
The exact equations and future data are
\[
 A_k'=d e^{2i\theta}B_k,\qquad B_k'=d e^{-2i\theta}A_k,\qquad
 d=\frac{q'-4B_0q}{4W^2},\qquad (A_k,B_k)(\infty)=(1,0).
\]
They follow by differentiation of the basis and use only \(q,q'\). Put \(Q_t=t+k\). The background symbol estimates give \(W\asymp Q_t\) and \(B_0=O(t^{-1})\). Integrating the Volterra equations gives
\[
 |d|\le CN(h)t^{1-\sigma}Q_t^{-2},\quad
 |B_k|\le CN(h)t^{2-\sigma}Q_t^{-2},\quad
 |A_k-1|\le CN(h)^2t^{4-2\sigma}Q_t^{-4}.
\]
The same bounds on differences follow by the integral equation with the appropriate two-profile factors. The difference of matched phases and any fixed number of its rescaled momentum derivatives are \(O(N(h_1-h_2)t^{2-\sigma})\), since the integral of \(|W_1-W_2|\) gives that bound. The unit Wronskian gives \(|A_k|^2-|B_k|^2=1\).

The needed momentum derivatives of \(W_0,B_0\) follow by differentiating the smooth background's modulated WKB Volterra equation. A fixed number of rescaled momentum derivatives of its phase grows by at most a polynomial in \(t+k\) times powers of \(1+\log(s/t)\) for future time \(s\). Choosing arbitrarily high trial order absorbs these powers in the integrated residual. Sine and cosine estimates give both first jets with the same differentiated bounds. The exact frequency consequently differs from the background free square root by the usual \(O(t^{-2}/Q_t)\) symbol, and preserves its radial phase-derivative lower bounds. The new factor \(q\) is independent of momentum and small relative to \(W_0^2\). These estimates require no time derivative of the perturbed metric above \(h'''\). [Background recursion and outgoing bounds](../massive-friedmann-ray/README.md#estimate-for-the-transported-stress)

## The renormalized energy estimate

Normalize the matter energy in the constraint by multiplying \(\kappa/3\) and dividing by the positive background factor \(2\mathcal H_0 D_0 a_0'/a_0^3\), where \(\mathcal H_0=a_0'/a_0\) and \(D_0=1-2\beta H_0^2\). In the radial integral the factor from proper energy \(a^{-4}\) and from this division is bounded and tends to a constant. Denote the normalized energy by \(\mathcal M(h)\). Let \(\mathcal E(h)=\mathcal M(h)-\mathcal M(0)-D\mathcal M(0)h\). We use the exact subtraction, including the metric-dependent coefficient of \(h'''\). The bound is
\[
 \|\mathcal E(h_1)-\mathcal E(h_2)\|_{Y_\sigma}
 \le C_R\,T^{4-\sigma}[N(h_1)+N(h_2)]\,N(h_1-h_2)
 \quad\text{for }N(h_j)\le R ,
 \tag{1}
\]
where \(\|f\|_{Y_\sigma}=\|t^\sigma f\|_\infty\). We give the ultraviolet and time estimates separately.

In the exact basis, the part with \(B_k=0,A_k=1\) is the bracket with zero mixing
\[
 \frac{W+\omega^2/W}{2}
  +\frac{B_0^2-2\alpha\mathcal H B_0-\alpha\mathcal H^2}{2W},
 \qquad \omega^2=k^2+m^2a^2,\quad \mathcal H=a'/a .
\]
The remaining pieces are an occupation term, twice this bracket times \(|B_k|^2\), and the cross term involving \(\overline A_k B_k e^{2i\theta}\). Its complex coefficient has
\[
 M_I=\alpha\mathcal H-B_0,\qquad
 M_R=\frac{\omega^2-W^2+B_0^2-2\alpha\mathcal H B_0-\alpha\mathcal H^2}{2W}.
\]
The factors of two or taking real parts do not affect the bounds below.

**Terms without mixing and the subtraction.** Set \(x=k/t\), \(J=t^2 a''/a\), \(G=t\mathcal H\), and \(F=a/t\). Write \(\Omega=(x^2+m^2F^2)^{1/2}\), \(e_0=t^2(W_0^2-k^2-U_0)\), so \(W=t(\Omega^2+t^{-4}(\alpha J+e_0))^{1/2}\), with \(e_0=O((1+x)^{-2})\). After the local third derivative is extracted, subtracting the physical degree-zero, -two and -four brackets leaves the signed radial integral of a smooth function of \(F,G,J\) of the form \(F_2(F,G;t)+t^{-4}F_4(F,G,J;t)\). Both functions have uniformly bounded derivatives through degree two on a fixed compact neighborhood of the background jet range. To verify the integrable bounds, at degree two the numerator is the difference
\[
 (b_0^2-2\alpha G b_0)-(b_\omega^2-2\alpha G b_\omega),
 \qquad b_0=tB_0,\quad b_\omega=t\omega'/(2\omega),
\]
divided by \(2\Omega\) before radial integration. The high-\(x\) terms of \(b_0,b_\omega\) are proportional to \(m^2\) or \(\alpha\) divided by \(x^2\); the signed \(x^{-3}\) term cancels by \(\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2=0\). At degree four, expand the square-root factors in \(t^{-4}(\alpha J+e_0)/\Omega^2\). Apart from the extracted \(X'\) term, \(X=a''/a\), the possible \(x^{-3}\) terms are proportional to \(\alpha^2J^2,\alpha^2G^2J\), with the same coefficients as the physical degree-four subtraction. They cancel and the remaining radial integrands, with their first two metric-jet derivatives, are integrable uniformly. The retained jet differences in \(F,G\) are \(O(N(h)t^{-\sigma})\) and in \(J\) are \(O(N(h)t^{2-\sigma})\). This bounds their two-profile Taylor remainder by \(C_R[N(h_1)+N(h_2)]N(h_1-h_2)t^{-2\sigma}\). The exact local term from the subtraction is \(3\hbar C_0\mathcal H X'/a^4\) in proper energy. The normalized third-derivative coefficient differs from its background value by \(O(N(h)t^{-\sigma-2})\). Multiplying by \(h'''=O(N(h)t^{2-\sigma})\) gives the same Taylor bound. The part of \(X'\) that uses background \(a_0'''\) or lower jets has that bound as well.

**Occupation term.** For \(k\lesssim t\) the pointwise Volterra bound, radial measure, and standing bracket \(O(t+k)\) give \(O(N(h)^2t^{4-2\sigma})\). For \(k\asymp K\ge t\), replace \(B_k\) by \(-\int_t^\infty d(s)e^{-2i\theta(s)}ds\); its difference contains \(A_k-1\) and has two more powers of the integral of \(|d|\). To bound the leading integral, square its smooth-cutoff momentum norm with radial energy weight of order \(K^4\) in the coordinate \(k=Kx\). On the block \(t\le s,u\le K\), two annular integrations by parts bound the kernel by \(C(1+K|s-u|)^{-2}\) times the product of the amplitude bounds. The Schur integral in \(u\) is \(O(K^{-1})\). Inserting \(d=O(N(h)s^{1-\sigma}/K^2)\) gives the squared shell bound \(O(N(h)^2 t^{3-2\sigma}/K)\). On each future dyadic block \(s,u\asymp S\ge K,t\), the phase derivative in \(x\) is comparable to \(K^2|s-u|/S\); its Schur integral is \(O(S/K^2)\). The shell norm on that block is \(O(N(h)K S^{-\sigma})\), and summing its norms before squaring is permissible. The remaining shells are summable in \(K\). For differences of two profiles expand the product of the leading integrals. Replacing one phase factor by its difference uses interpolation between the two phases and a smooth symbol bounded by \(O(N(h_1-h_2)t^{2-\sigma})\), including rescaled momentum derivatives. Each interpolated phase obeys the same gradient bounds. The resulting quadratic difference is bounded by the product in (1) times \(Ct^{4-2\sigma}\). The terms containing the Volterra error \(A_k-1\) are absolutely radially integrable and satisfy this bound as well.

**Mixed term.** Replace \(A_k\) by \(1\) and \(B_k\) by the same leading integral. Errors \(A_k(t)-1\) and \(B_k-B_{k,1}\) contribute additional \(Q_t^{-4}\) and \(Q_t^{-6}\), respectively, with Taylor differences bounded by the factor in (1). The leading mixed integral has \(M(t,k)d(s,k)e^{-2i\int_t^sW(u,k)du}\). Uniformly on the ball, \(M_I=O(t^{-1})\), \(M_R=O(t^{-2}/Q_t)\), and their differences are respectively \(O(N(h_1-h_2)t^{-\sigma-1})\) and \(O(N(h_1-h_2)t^{-\sigma}/Q_t)\). The linear part of \(d\) is \(O(N(h)s^{1-\sigma}/Q_s^2)\), and the two-profile Taylor difference of \(d\) has size \(O([N(h_1)+N(h_2)]N(h_1-h_2)s^{1-2\sigma}/Q_s^2)\). The part of the Taylor difference from the denominator also gains \(O((s/K)^2)\) on high shells \(K\ge s\). All displayed bounds hold in a fixed number of rescaled momentum derivatives.

For low momenta, the stationary radial estimate of the [linear inverse](../massive-friedmann-ray/README.md#estimate-for-the-transported-stress) uses \((1+t^2\log(s/t))^{-3/2}\). The leading normalized mixed envelope is at most \(C N(h)t^2s^{-1-\sigma}\). Its time integral with that decay is \(O(N(h)t^{-\sigma})\). A difference after linearization contributes an additional \(t^{2-\sigma}\) or a better factor by the jet bounds and the phase interpolation. On a high shell \(k\asymp K\ge t\), at near lag \(r=s-t\le K\) the leading free product of \(M_I\) and \(d\) is \(\alpha\mathcal H(t)q'(s)/(4k^2)\) at phase \(2kr\). The signed sum vanishes for the full nonlinear \(q'\), by \(\sum c_i\alpha_i m_i^2=\sum c_i\alpha_i^2=0\). The same cancellation applies to the linear part and to its Taylor difference. Replacing free factors by the actual factors gains \((t/K)^2(1+Kr)^3\). This is from amplitude differences of relative size \(O((s/K)^2)\), from \(B_0=O(t/K^2)\), or from interpolating the phase difference of size \(O(Kr(s/K)^2)\) with the same derivative bounds. Each interpolated phase has derivative bounded below by \(cKr\). The Taylor differences in the phase or amplitude add at most \(C_R[N(h_1)+N(h_2)]N(h_1-h_2)t^{2-\sigma}\) to the linear envelope with the linear \(N(h)\) removed. Radial integrations on smooth annular cutoffs absorb the polynomial in \(Kr\) and give a summable shell series. The real \(M_R\) term already has another \(K^{-1}\). On the far lag \(r\ge K\) the radial phase bound is \(cK^2\log(1+r/K)\); repeated integrations give a summable series with the same time weight. The mixed two-profile Taylor remainder is therefore \(O([N(h_1)+N(h_2)]N(h_1-h_2)t^{2-2\sigma})\).

These estimates yield locally uniform ultraviolet convergence in the common Abel prescription. Ordinary sharp radial cutoffs have the same limit. Only the final annulus lacks the smooth radial cutoff. One integration by parts with its endpoint terms gives \((1+Kr)^{-1}\) at near lag. The signed imaginary free product has already canceled. The remaining near-lag bound on this annulus is \(C N(h)s^{3-\sigma}/(tK)\), which is integrable in lag with a constant independent of \(K\) for \(\sigma>4\) and tends to zero. At far lag one integration gives an error \(O(N(h)K^{1-\sigma}/t)\). The real mixed term is summable after oscillatory annular integration. On the final incomplete annulus one integration by parts, including the endpoint, bounds its contribution by \(O((1+\log K)/K)\) on compact observation intervals. The terms without mixing and the occupation term are absolutely integrable in momentum. The exact energy limits are continuous in time by the same local bounds. The linear part equals the closed linear response on smooth compact directions by differentiation inside the exact mode formula. For general weighted data the future cutoffs converge on compact observation intervals, giving the same linear part by the estimates in this proof and the linear inverse. Combining the standing, occupation and mixed estimates proves (1).

## Solving the constraint

For the unknown \(u\) use the complete weighted \(C^3\) norm
\[
 \|u\|_{Z_\epsilon}=\|t^{\sigma-1}u\|_\infty+\|t^\sigma u'\|_\infty
      +\sqrt\epsilon\,\|t^{\sigma-1}u''\|_\infty
      +\epsilon\|t^{\sigma-2}u'''\|_\infty .
\]
Use the boundary data \(u'(T)=0\), \(u(\infty)=0\). The [exact linear inverse](../massive-friedmann-ray/README.md#the-linear-domain-and-inverse) maps \(Y_\sigma\) to this space uniformly for small positive \(\epsilon\) and late \(T\). The unweighted metric norm satisfies \(N(a_0'u)\le C\epsilon^{-1}\|u\|_{Z_\epsilon}\) when \(\epsilon\le1\).

The normalized geometric constraint is a smooth function of \(h/a_0\) and \(h'\) with bounded Taylor coefficients, after the common background differentiation factor. Its nonlinear remainder has \(Y_\sigma\) difference bound \(C T^{-\sigma}(\|u_1\|_{Z_\epsilon}+\|u_2\|_{Z_\epsilon})\|u_1-u_2\|_{Z_\epsilon}\). This follows directly by Taylor expansion of \(a'^2/a^4-\beta a'^4/a^8-A^2/a^4\) before dividing by the fixed factor of order \(t^{-4}\). The source \(\epsilon\mathcal M(0)\) is bounded by \(C\epsilon\) in \(Y_{16}\), since the energy decays as \(a_0^{-20}\). In a ball \(\|u\|_{Z_\epsilon}\le M\epsilon\), the stress remainder multiplied by \(\epsilon\) has Lipschitz bound \(C(M)T^{4-\sigma}\), by (1) and the two factors of \(N\). Choose \(M\) larger than twice the normalized source times the uniform linear inverse bound. Then choose \(T\) large and \(\epsilon\) small enough that the sum of the nonlinear Lipschitz constants times that inverse bound is less than \(1/2\). The resulting contraction maps the ball into itself. Its fixed point solves the actual energy constraint with the specified out prescription. The local uniqueness statement is on this weighted ball with the same boundary data.

Since \(\mathcal H>0\) and the renormalized energy is continuous, \(P=-\rho-\rho'/(3\mathcal H)\) defines a distributional pressure. One can approximate the \(C^3\) profile by smooth future-cutoff profiles with a common bound in the metric norm. The energy estimates give locally uniform convergence. For each smooth profile, conservation of the subtracted stress fixes the pressure and passes to the distributional formula. On the solution the constraint equates the massive energy to a \(C^2\) expression in the metric for each fixed nonzero \(\epsilon\), so the distributional pressure has a \(C^1\) representative. The spatial equation follows by differentiating the constraint and using conservation. A pointwise fourth-order pressure, usual smooth Hadamard regularity and stability against inhomogeneous perturbations require further estimates.

## Replay

Run the Python 3 companion. Its finite-pulse model compares the exact outgoing change of basis with direct integration of the original oscillator, checks Wronskian preservation, and verifies the quadratic remainder under variation of the pulse strength. This is a check of the basis algebra and the perturbative rate. The proof above supplies the momentum and fixed-point estimates.
