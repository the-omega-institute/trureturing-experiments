# Exclusion of regular and earlier-escaping rays from the critical record defect

The two-standing radiation polynomial has a remaining possible reverse dissipation atom \(Q_c\) at its first critical reading. On the longitudinal critical scale \(x=h^{-3/4}X,\ \eta=h^{-1/4}P\), with \(h\) the time to criticality, we strengthen the preceding microlocal result in two ways. The compact regular-flow exclusion holds also at the zero-position line where the leading transverse gap disappears, and for transverse index windows growing as \(h^{-\alpha}\), \(\alpha<1/2\). On compact regions whose leading reversed rays escape to infinity at strictly positive time before the critical reading, we prove an operator-norm small reverse bulk limit for each fixed transverse channel by superposition of the actual compensated outgoing packets. The entire bounded longitudinal phase plane is thereby classified, except for a single critical-arrival stable curve on each half-plane. Any residual critical entrance mass visible in these fixed transverse channels must concentrate on these curves.

[Two-standing coefficients and positive drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Exact forward crossing and norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Scaling, orientation and the exact longitudinal classification

Use the analytic drift time, with critical reading \(c\), and the fixed canonical shear at the double pure second-mode slope. Its longitudinal quartic is \(x^4 f(t,\eta/x)\), with
\[
 f(c,0)=f_y(c,0)=0,\quad \kappa=f_t(c,0)>0,\quad a=-f_{yy}(c,0)/2>0.
\]
The transverse quadratic along this direction is negative definite. As in the regular-flow result, use the unitary position dilation \((\mathcal D_h u)(X)=h^{-3/8}u(h^{-3/4}X)\), with the fixed canonical shear and transverse chart included in \(\mathcal D_h\). The longitudinal Weyl parameter of the scaled equation is \(h\), and the transverse one is one. The leading scaled forward symbol for \(t=c+h\tau\) is
\[
 p_0(\tau,X,P)=\kappa\tau X^4-aX^2P^2.
\]
For reverse evolution from the terminal physical time \(c+h\), use \(r=1-\tau\). The reversed leading symbol is
\[
 p_{\rm rev}(r,X,P)=aX^2P^2-\kappa(1-r)X^4.
 \tag{1}
\]
The analytic lower shift of the reversed full generator, with the real time ordering reversed, is exactly the adjoint of the lower-shift original evolution, by its source derivative and Schwarz adjoint identity. Thus the reversed real propagator is \(V(t(r_0),t(r_1))^*\) for \(r_0<r_1\), where \(t(r)=c+h(1-r)\).

We classify every finite starting point \((X,P)\) at \(r=0\) for (1). If \(X=0\), the flow is stationary. If \(X\ne0\), its sign is preserved while the flow is finite. Reflect both canonical letters for the negative half-plane and consider \(X>0\).

The exact energy derivative of (1) is \(\kappa X^4\). In particular a trajectory on which \(X\) stays bounded up to a finite \(r\le1\) has bounded \(XP\). The identity \(X'/X=2aXP\) then gives a positive lower bound for \(X\), so \(P\) is bounded as well. This proves that a finite-time failure of ordinary ODE continuation forces unbounded \(X\).

For \(r<1\), write \(\tau=1-r>0\), \(Y=P/X\), \(\ell=X^{-2}\). The compactified equations on an outgoing portion with \(Y>0\) are
\[
 \ell'=-4aY,\qquad \ell (Y^2)_\ell=2Y^2-2\kappa\tau/a,
 \qquad r_\ell=-(4aY)^{-1}.
 \tag{2}
\]
If unboundedness occurs at some \(r_e<1\), the energy lower bound implies that \(|Y|\) is bounded below once \(X\) is sufficiently large and \(r\) is close to \(r_e\). At an upward crossing of such a large radius one has \(Y>0\). While \(X\) stays above the radius, \(Y\) cannot cross zero, so \(X\) increases from then on and tends to infinity. Integrating the middle equation of (2) gives
\[
 Y^2(\ell)=\frac{\ell^2}{\ell_0^2}Y^2(\ell_0)
              +\frac{2\kappa}{a}\ell^2
                   \int_\ell^{\ell_0}\frac{\tau(v)}{v^3}\,dv .
\]
Here \(\tau\) stays strictly positive and bounded, and \(r_\ell\) is bounded by the lower bound on \(Y\). This formula, or its version subtracting \(\kappa\tau(\ell)/a\), shows that \(Y\) is bounded and
\(Y=\rho(r)+O(\ell)\), where \(\rho(r)=\sqrt{\kappa(1-r)/a}\) is the outgoing simple root. Thus every earlier-escaping ray eventually enters the strictly outgoing compactified chart of the compensated packet construction.

For a ray defined on \(0<\tau\le1\), put
\[
 \sigma=-\log\tau,\quad
 q=\log X-\tfrac34\sigma-q_*,\quad
 v=2a\tau XP-\tfrac34,\qquad
 e^{4q_*}=\frac{3}{32a\kappa}.
\]
Hamilton's equations give exactly
\[
 q_\sigma=v,\qquad
 v_\sigma=-v+F(q),\qquad F(q)=\tfrac34(e^{4q}-1). \tag{3}
\]
If it enters \(q>0,v\ge0\), the force is positive, so \(v>0\) thereafter and \(q\) increases without bound if the trajectory is complete. Indeed any positive lower bound for \(q\) gives a positive lower bound for \(v\) after some time. For a sufficiently large \(q\), \(w=ve^{-2q}\) satisfies
\[
 w_\sigma=-w+(\tfrac34-2w^2)e^{2q}-\tfrac34 e^{-2q}.
\]
Choose a small \(d>0\) with \(2d^2<3/4\). While \(0\le w\le d\), this derivative is positively bounded below at sufficiently large \(q\). It crosses \(d\) in finite time, after which the vector field at \(w=d\) points upward. Then \(q_\sigma\ge d e^{2q}\), giving finite-\(\sigma\) blowup. Hence the outward positive quadrant is the earlier-escape case.

If the ray enters \(q<0,v\le0\), it remains there, with \(v<0\) and \(q\to-\infty\). The equation for \(v\) gives \(v\to-3/4\). Eventually \(q\le C-\sigma/2\), so \(F(q)+3/4=O(e^{-2\sigma})\). Integrating the damped equation shows that \(v+3/4=O(e^{-\sigma})\) with a finite limit for \(e^\sigma(v+3/4)\). In particular \(q+3\sigma/4\) has a finite real limit. Thus \(X\) tends to a strictly positive finite value, and \(XP=(v+3/4)/(2a\tau)\) tends to a finite value. The original \((X,P)\) flow is regular to \(r=1\).

The only remaining complete trajectories are the saddle itself and those which stay in an inward-sign quadrant \(q>0,v<0\) or \(q<0,v>0\). Crossing \(q=0\) at nonzero velocity enters one of the already classified outward quadrants. Reaching \(q=v=0\) at finite time gives the constant trajectory by uniqueness. On a trajectory staying in an inward quadrant, \(q\) is monotone and bounded. The damped equation bounds \(v\) and its derivative, and \(\int|v|d\sigma<\infty\) forces \(v\to0\). The remaining force at the limiting \(q\) must vanish, so \(q\to0\). This is precisely the stable manifold of the saddle of (3), whose linearized characteristic polynomial is \(\lambda^2+\lambda-3\). Its local stable manifold is a smooth one-dimensional curve. The full stable set is obtained by its finite-time inverse flow, and every point in it has critical-arrival scale \(X\asymp\tau^{-3/4}\). This proves the trichotomy for every finite initial point without assuming global existence in a quadrant.

Both regular and earlier-escaping sets are open. For regularity this follows by compact ODE stability on \([0,1]\). For earlier escape, reach a sufficiently large finite \(X\) in the chart (2), with \(r\) separated from 1. The stable compactification used below persists on a neighborhood of this finite point and keeps its escape times separated from 1. The same reasoning shows that a compact subset of either set is covered by finitely many uniform local flow tubes. We write \(\mathcal S_c\) for the remaining critical-arrival set in the original scaled longitudinal initial plane, the two reflected stable curves given by (3). The line \(X=0\) belongs to the regular set.

## Regular-flow estimate without a transverse gap

Choose any \(\chi\in C_c^\infty(\mathbb R^2)\) supported in the regular set. Its backward \(p_0\) flow from \(\tau=1\) to 0 stays in a compact region even when the cutoff meets \(X=0\). Let \(\Pi_N\) be the first \(N+1\) eigenstate projection of the fixed definite transverse oscillator, indexed from zero. The expansion of the actual scaled polynomial, with \(h=\epsilon^2\), is
\[
 P_h=p_0\,1+h^{1/2}D_1+hD_2+h^{5/4}D_{5/4}+\mathcal E_h.
 \tag{4}
\]
The first transverse coefficient \(D_1\) is diagonal in the fixed oscillator basis, including all scalar terms. The other two displayed coefficients have transverse degree at most two. The remainder on a compact longitudinal region is a sum of \(O(h^{3/2})\) coefficients of transverse degree at most two and \(O(h^2)\) coefficients of transverse degree at most four, with uniform fixed-order longitudinal derivative bounds. These are the exact monomial orders of the regular-flow result. In particular the cubic contributes \(h^{5/4}\).

Fix any \(\alpha<\beta<1/2\), with \(\alpha\ge0\). Let the input transverse window satisfy \(N+1\le C h^{-\alpha}\), and choose \(K=\lfloor h^{-\beta}\rfloor\). Introduce a smooth compact longitudinal cutoff equal to one on a neighborhood of the flow tube. Use it to extend \(p_0,D_1,D_2,D_{5/4}\), and quantize their sum in (4) after compression to \(\Pi_K\). This gives a bounded Hermitian matrix pseudodifferential operator on the longitudinal Hilbert space with the finite set of transverse coordinates. Its equation with coefficient \(ih\) defines a unitary evolution \(S^K_h\) on that subspace. We will use this compact matrix evolution only to construct approximate paths for the full polynomial.

The powers of \(W_\perp=1+N_\perp\) have uniform moment bounds on these paths. In fact the scalar \(p_0\) and the diagonal \(D_1\) commute with every such power. For the remaining coefficients, the matrix of \(i[P_h^K,W_\perp^{2m}]/h\), conjugated by \(W_\perp^{-m}\), consists of bounded finite-band entries. Each transverse quadratic entry has size \(O(n+1)\), and the difference of neighboring weights \(w^{2m}\) has size \(O_m(w^{2m-1})\). The longitudinal compact symbol operators satisfy the corresponding uniform norm bounds. The row and column Schur estimate proves a uniform relative form bound, and Gronwall gives
\[
 \|W_\perp^m S_h^K(\tau,1)(\chi^w\otimes\Pi_N)F\|
                 \le C_m (N+1)^m\|F\|. \tag{5}
\]
The same calculation gives each fixed longitudinal weighted Sobolev moment, including mixed moments with \(W_\perp^m\). Indeed the commutator of a fixed power of \(1+X^2+(hD_X)^2\) with compact scalar or matrix symbols has an additional factor \(h\), and the derivative bounds for the compressed symbols are uniform because \(h^{1/2}(K+1)=o(1)\). Conjugation by transverse weights changes those symbol bounds only by fixed constants because of the finite band.

Here is the needed longitudinal localization estimate, including its uniformity for the matrix evolution. Transport finitely many nested scalar cutoffs \(\theta_j(\tau)\) along the extended \(p_0\) flow, each equal to one on a neighborhood of the preceding support, the innermost equal to one near \(\operatorname{supp}\chi\) at \(\tau=1\). All supports stay in the chosen larger compact tube. The Heisenberg derivative of \((1-\theta_j)^w\) for the compressed generator has symbol of size \(O(h^2+h^{1/2}(K+1))\), up to arbitrarily high semiclassical-order remainders. For the leading scalar part, its first Poisson bracket cancels the time derivative of the transported cutoff. In the other terms, the scalar cutoff commutes pointwise with the matrix coefficients, so every commutator gains \(h\) in Weyl composition. Each retained symbol term is supported in the cutoff transition, where \(1-\theta_{j-1}\) is identically one. Thus the Heisenberg error operator can be right-composed with \((1-\theta_{j-1})^w\), with an arbitrarily high-order weighted remainder. This follows by the finite Weyl product expansion and the disjoint supports of the symbol derivatives. The smooth compact longitudinal symbols give uniform bounds on these remainders in fixed weighted operator norms, including after finite-band transverse weight conjugation.

The Duhamel identity for the cutoff expectation as an operator intertwining \(S^K_h\) integrates these Heisenberg errors over an interval of length one. The initial product \((1-\theta_j(1))^w\chi^w\) is of arbitrarily high order. Induction through the nested cutoffs therefore gives an additional factor \(h^{1/2}(K+1)+h^2\) per layer, starting from the bounded evolution at the innermost layer. The uniform weighted energy bounds above apply to the Duhamel propagators. Since \(\beta<1/2\), take as many fixed layers and as high a Weyl expansion order as needed. The resulting localized path has arbitrarily high-order small norm outside its compact tube, in each fixed longitudinal weighted norm. This proof only uses scalar transported observables and is valid even where the transverse oscillator gap vanishes.

Put \(F_0=(\chi^w\otimes\Pi_N)F\) and \(u_h(\tau)=S^K_h(\tau,1)F_0\). To estimate its full residual, on the compact region evaluate \(\mathcal E_h^w\) using (5) with \(m=1,2\). This has norm bounded by
\[
 C\big(h^{3/2}(N+1)+h^2(N+1)^2\big)\|F\|.
\]
The leading diagonal truncated term does not leak across \(\Pi_K\). Leakage of the transverse quadratic terms after division by \(h\) is bounded by \(C_m(K+1)[(N+1)/(K+1)]^m\|F\|\), since the only leaking columns are within the fixed band of the cutoff edge. By \(\alpha<\beta\) this is of arbitrarily high order with a sufficiently large fixed \(m\). Outside the compact region, the longitudinal weighted localization just proved absorbs the polynomial growth of the full symbol and the finitely many transverse levels reached by the actual polynomial. Thus the divided residual for the full generator is
\[
 \sup_\tau h^{-1}\|(P_h^w-ih\partial_\tau)u_h\|
       \le C\big(h^{1/2}(N+1)+h(N+1)^2\big)\|F\|. \tag{6}
\]
At fixed \(h\), the path is Schwartz, since its longitudinal initial cutoff is smoothing, the compact matrix evolution preserves Schwartz functions and the transverse range is finite.

The initial approximate state \(\mathcal D_h^{-1}u_h(0)\) has exactly the terminal norm of \(\mathcal D_h^{-1}F_0\). Positive-shift Duhamel and weak lower semicontinuity give an error bounded by the right side of (6) for the full actual propagation \(V(c+h,c)\) on that initial state. Use \(Q_c(r)\le1-V(r,c)V(r,c)^*\) and the same approximate reachability inequality as in the regular-flow result. This proves the stronger bound
\[
 \boxed{\displaystyle
  \|Q_c(c+h)^{1/2}\mathcal D_h^{-1}(\chi^w\otimes\Pi_N)\|
       \le C h^{1/4}(N+1)^{1/2},\quad N+1\le C h^{-\alpha},\quad
          \alpha<1/2. }\tag{7}
\]
The constants may depend on the fixed exponents and compact cutoff. This gives the regular-flow exclusion on the entire regular set, including \(X=0\).

## A uniform outgoing ray chart for reversed earlier escape

Take a finite point of the earlier-escaping set. Follow its reversed leading trajectory to a large positive radius \(A_0\) at a finite reversed time \(r_0<1\). For the negative half-plane apply the joint canonical reflection. By (2) the slope at that point is \(\rho(r_0)+A_0^{-2}J_*\), with \(J_*\) bounded along its approach to infinity. We choose \(A_0\) large enough that the remaining travel time is short and the ray's eventual escape time stays separated from 1.

Fix a transverse index \(n\). At small \(\epsilon=\sqrt h\), the exact real scaled reversed symbol takes the form of the actual compensated packet symbol with the reversed sign and time argument,
\[
 \mathcal H_\epsilon^{\rm rev}(r,X,P)
   =X^4 f_\epsilon^{\rm rev}(r,Y)
      +\epsilon X^2 K_\epsilon^{\rm rev}(r,X,Y)+\epsilon^4 E_\epsilon^{\rm rev}(r),
 \qquad Y=P/X.
\]
The pure function tends to \(aY^2-\kappa(1-r)\) smoothly, and the transverse quadratic is now positive definite. The derivative \(\partial_r f_\epsilon^{\rm rev}\) is strictly positive uniformly on the tube. It is the same pure time derivative as in the forward analytic-shift argument. Use the instantaneous full transverse quadratic eigenvalue for \(n\) in the scalar eikonal. Writing \(\ell=X^{-2}\), this gives scalar \(X^4 F_\epsilon\) with
\[
 F_\epsilon(r,Y,\ell)=f_\epsilon^{\rm rev}(r,Y)+\ell q_\epsilon(r,Y,\sqrt\ell),
 \qquad q_\epsilon=O(\epsilon)
\]
with uniform smooth differentiated bounds. The simple outgoing root \(\rho_\epsilon(r)\) of the pure function has \(g_\epsilon(r)=f_{\epsilon,Y}^{\rm rev}(r,\rho_\epsilon(r))>0\), uniformly separated from zero near the strict escape time.

Use a family of initial phases at \(r=r_0\),
\[
 S_0(A,\xi)=\tfrac12\rho_\epsilon(r_0)A^2+J_*\log A+A\xi ,
 \tag{8}
\]
with \(A\) in a fixed small relative neighborhood of \(A_0\), and \(|\xi|<d/A_0\) for a fixed \(d>0\). Their initial slopes are \(\rho_\epsilon(r_0)+J_*/A^2+\xi/A\). Thus \(J=(Y-\rho_\epsilon(r))/\ell\) is initially \(J_*+A\xi\), uniformly bounded as the finite entry radius is enlarged. The initial point of the exact perturbed ray is in the interior of such a graph chart at sufficiently small \(\epsilon\).

The characteristic equations for \(F_\epsilon\) in \(\ell\) are
\[
 r_\ell=-(2F_{\epsilon,Y})^{-1},\qquad
 \ell Y_\ell=(2F_\epsilon-\ell F_{\epsilon,\ell})/F_{\epsilon,Y}.
\]
They give the same regular-singular system used in the prior packet proof,
\[
 \ell J_\ell=J+b_\epsilon(r)+R_\epsilon(r,J,\sqrt\ell),\qquad
 b_\epsilon(r)=
   \frac{q_\epsilon(r,\rho_\epsilon(r),0)+\rho_\epsilon'(r)/2}{g_\epsilon(r)} ,
 \tag{9}
\]
where \(R_\epsilon=O(\sqrt\ell+\ell|J|+\ell|J|^2)\) on bounded \(J\)-sets and \(\partial_J R_\epsilon=O(\ell)\). All displayed coefficients and their fixed-order derivatives in the regular variables are uniformly bounded on a strict-time neighborhood. The signs follow by differentiating \(Y=\rho_\epsilon(r)+\ell J\) and using \(r_\ell<0\).

Let \(s=-\log(\ell A^2)\), so \(\ell=A^{-2}e^{-s}\). The \(J_s\) equation has leading \(-J-b_\epsilon\). Choose a sufficiently large fixed \(J\)-bound and then a sufficiently large \(A_0\). The vector field at both ends of that interval points inward for all \(s\ge0\). Thus \(J\) stays bounded and \(r_s=\ell/(2F_{\epsilon,Y})=O(\ell)\) gives \(r-r_0=O(A_0^{-2})\), ensuring the chosen strict-time margin through \(\ell=0\). The root \(g_\epsilon\) remains separated.

We need uniform noncausticity in both labels. Differentiate in \(A\) at fixed \(s\). Using \(\ell_A=-2\ell/A\), the damped \(J_A\) equation has coefficient \(-1+O(\ell)\), source \(O(|r_A|+\sqrt\ell/A)\), and initial \(J_A=\xi=O(A_0^{-1})\). The \(r_A\) equation has source \(O(\ell/A+\ell^2|J_A|)\) and integrable coefficient \(O(\ell)\) on \(r_A\). Damped Gronwall and \(\int_0^\infty\ell\,ds=A^{-2}\) give \(\sup|r_A|=O(A_0^{-3})\), \(\sup|J_A|=O(A_0^{-1})\). More precisely,
\[
 \partial_A r_s=-\frac{\ell}{A g_\epsilon(r_0)}
                         +O(A_0^{-5}e^{-s}).
\]
This follows by \(r-r_0=O(A_0^{-2})\), \(F_{\epsilon,Y}=g_\epsilon(r)+O(\ell)\), and the derivative bounds just proved. Integration yields
\(\partial_A r|_s=-(1-e^{-s})/[A^3g_\epsilon(r_0)]+O(A_0^{-5})\).
Passing to the derivative at fixed \(\ell\) adds \(-2r_s/A\). Hence on the whole tube, including its limiting endpoint,
\[
 \left.\partial_A r\right|_\ell
       =-\frac{1}{A^3 g_\epsilon(r_0)}+O(A_0^{-5})<0 . \tag{10}
\]
Here \(A_0\) is fixed large independently of \(\epsilon\), and all constants may depend on the chosen strict-time neighborhood and \(J_*\). This gives the quantitative noncaustic escape margin.

Repeated differentiation in \(A,\xi\) of the two equations (9) gives the same stable triangular bounds as preceding critical packets, since \(J\) is uniformly bounded and the \(r_s\) equation has the integrable factor \(\ell\). Each differentiated \(J_s\) equation has damping and bounded lower derivative sources. Each differentiated \(r_s\) equation has an integrable right side. Induction gives bounded derivatives of all fixed orders in the label pair, with limits of the time derivatives in the labels at \(\ell=0\). Logarithmic \(\ell\) derivatives have the usual bounds from (9), with an extra factor \(\ell\) for positive-order logarithmic derivatives of \(r\). At fixed \(r\), invert the label \(A=A(r,\ell,\xi)\) using (10). In particular \(A_\ell=-r_\ell/r_A\) is strictly negative with magnitude uniformly bounded above and below. Its fixed-order \(\xi\) derivatives are bounded, by differentiation of this formula and the inverse label equation. The functions \(Y-\rho_\epsilon(r)=\ell J\), their fixed-\(r\) derivatives in \(\xi\), and their \(j\)-th positive \(X\)-derivatives have bounds \(O(X^{-2-j})\), with \(j=0\) allowed. The smooth eikonal phase \(S(r,X,\xi)\) determined by (8) satisfies \(\partial_\xi S=A(r,\ell,\xi)\), because its \(\xi\) derivative is transported by the scalar Hamilton velocity. We have therefore obtained the uniform mixed derivative
\[
 \partial_\ell\partial_\xi S=A_\ell,\qquad
             0<d_0\le|A_\ell|\le d_1 .
 \tag{11}
\]
All initial compact label and \(\xi\) supports below lie strictly inside the extended graph family.

## Operator norm estimate for earlier-escaping packets

For a fixed \(A\)-cutoff \(a_0\) in the chart and \(\xi\)-cutoff \(b_0\), let
\[
 s_0(X)=\tfrac12\rho_\epsilon(r_0)X^2+J_*\log X
\]
on the initial support, extended smoothly in the complement. Write the initial scalar data as
\[
 T_{0,h}f(X)=e^{is_0(X)/h}a_0(X)b_0(hD_X)e^{-is_0(X)/h}f(X).
\]
In semiclassical Fourier representation these data are a superposition of the phases (8) with coefficient \(b_0(\xi)\widehat{(e^{-is_0/h}f)}_h(\xi)\), using the unitary Fourier transform with phase \(-X\xi/h\). The cutoffs can equal one on a smaller neighborhood of the finite tail point.

For each \(\xi\) use the corrected actual compensated outgoing packet for phase \(S\) and initial amplitude \(a_0\). Its scalar half-density is transported along the instantaneous-eigenvalue eikonal, including the scalar Berry transport factor. The transverse eigenvectors are chosen in the spatial parallel gauge. The expansion and estimates of the preceding actual critical-packet construction apply here with a strictly positive reversed transverse quadratic, the same positive gap magnitude and \(g_\epsilon>0\). For clarity its key cancellation is the asymptotic form
\[
 \phi=\phi_\infty+X^{-1}\phi_1+O_{\mathcal S}(\epsilon X^{-2}),
 \quad \phi_1=O_{\mathcal S}(\epsilon^{3/2}),\quad
 D_v\phi=-g_\epsilon X\phi_1+O_{\mathcal S}(\epsilon).
\]
Here \(O_{\mathcal S}\) denotes a bound in every fixed transverse Schwartz seminorm, and \(D_v\) is the scalar characteristic material derivative. The cubic supplies the \(X^{-1}\phi_1\) term. The corrected amplitude is the scalar half-density \(A_{\rm amp}\) times
\[
 \phi+X^{-1}\chi_{\rm tail}\zeta,\qquad
 [\epsilon(K_\infty-\lambda_\infty)+ihg_\epsilon]\zeta=-ihg_\epsilon\phi_1.
 \tag{12}
\]
The tail cutoff vanishes on the finite initial packet. The inverse gap in (12) acts on the finite oscillator band perpendicular to \(\phi_\infty\), giving \(\zeta=O_{\mathcal S}(\epsilon^{5/2})\). The imaginary contribution \(ihg_\epsilon\) cancels the exact derivative of \(X^{-1}\) along the outgoing velocity. This retains the full physical cubic and Weyl lower terms. The signs continue to hold for the reversed generator, since its pure root derivative is positive and the reversed transverse gap is real and bounded away from zero.

The differentiated bounds established in (9)–(11) meet the characteristic and symbol hypotheses of the previous compensated packet calculation. In particular \(A_{\rm amp}\) and every fixed-order \(\xi\) derivative, after \(j\) position derivatives, are bounded by \(C X^{-3/2-j}\) in the tail. This follows from the half-density \(|\partial_X A|^{1/2}\), (11), and the scalar connection integral in the compactified label chart. The eigenvector expansion, the material derivative bound and the inverse-radius cancellation (12) hold after any fixed number of \(\xi\) derivatives. Indeed \(\partial_\xi^k(Y-\rho_\epsilon)=O(X^{-2})\), all fixed differentiated chart parameters are bounded, and differentiating the exact linear cancellation in (12) preserves it. With the phase removed, the exact finite Weyl residual divided by \(h\) is therefore
\[
 r_\epsilon(r,X,\xi),\qquad
 \|\partial_\xi^j r_\epsilon(r,X,\xi)\|_{L^2_{\rm trans}}
                           \le C_j\epsilon X^{-3/2}. \tag{13}
\]
At finite radius the same estimates are ordinary compact symbol estimates. To see the powers in (13), each longitudinal derivative factor \(h\) in the conjugated quartic Weyl monomial lowers the longitudinal power multiplying the half-density by two. All terms of at least second order in \(h\), after division by \(h\), are \(O(h X^{-3/2})\). The leading transport terms in the transverse eigenvector derivative are canceled exactly by (12); the remaining leading terms have order \(O(\epsilon X^{-3/2})\). The mixed first Weyl derivative has coefficient \(O(\epsilon^2 X)\), giving an integrable \(O(\epsilon^2 X^{-3/2})\) error. The transverse-only remainder is \(O(\epsilon^4)\) before division by \(h=\epsilon^2\). Differentiating these estimates in the graph label \(\xi\) uses \(\partial_\xi^k S_X=O(X^{-1})\) for \(k\ge1\), so it introduces no larger longitudinal power. The amplitude and residual extend by zero across finite-radius support endpoints, because the graph labels were extended beyond their smooth initial cutoffs. Choose a time \(r_1<1\) after all packets in these label windows escape. At \(r_1\) the packet is identically zero.

Superpose the outgoing packets on the Fourier coefficients of the arbitrary input \(f\). It is essential to obtain an operator estimate from (13). In the variable \(\ell=X^{-2}\) the unitary half-density has factor \(X^{3/2}/\sqrt2\). The residual amplitude, including \(b_0(\xi)\), and its fixed number of \(\xi\) derivatives are thus uniformly \(O(\epsilon)\) in transverse norm. Consider the operator with kernel
\[
 (2\pi h)^{-1/2} e^{iS(r,\ell,\xi)/h}
                            \widehat r_\epsilon(r,\ell,\xi),
\]
from \(L^2(d\xi)\) into the longitudinal-transverse space. The hat on \(r_\epsilon\) here denotes precisely the change of half-density and inclusion of \(b_0\). Its product with its adjoint has integral kernel on \((\ell,\ell')\), valued in bounded transverse operators,
\[
 (2\pi h)^{-1}\int
  e^{i(S(r,\ell,\xi)-S(r,\ell',\xi))/h}
  \widehat r_\epsilon(r,\ell,\xi)\widehat r_\epsilon(r,\ell',\xi)^*\,d\xi .
\]
On the common support, the two graph labels lie in the same connected extended chart. By (11) the \(\xi\) derivative of the phase difference has magnitude at least \(d_0|\ell-\ell'|\), and its fixed higher \(\xi\) derivatives are at most \(C_j|\ell-\ell'|\), by the differentiated \(A_\ell\) bounds. The smooth cutoff supports permit repeated integration by parts in \(\xi\) without boundary terms. Two such integrations, combined with the direct bound when \(|\ell-\ell'|\le h\), give kernel norm at most
\[
 C\epsilon^2 h^{-1}(1+|\ell-\ell'|/h)^{-2}.
\]
The scalar Schur estimate, applied to the transverse operator norm, yields residual operator norm \(C\epsilon\), uniformly on the compact reverse time interval. The same argument gives uniform packet operator norm, replacing \(O(\epsilon)\) by \(O(1)\) in the amplitude bounds. At the initial finite radius the actual transverse eigenvector differs from its fixed critical eigenvector \(\phi_n\) by \(O_{\mathcal S}(\epsilon)\) with fixed-order \(\xi\) derivatives. The initial kernel version of the same estimate bounds the initial difference from \(T_{0,h}f\otimes\phi_n\) by \(C\epsilon\|f\|\).

The positive-shift limit is justified for these superpositions as well. At fixed \(h\) apply the actual transported damping \(\exp(-\omega\mathscr D(r,X,\xi))\), whose scalar transport source is the positive pure quartic time derivative of the reversed generator. Its growth is comparable to \(X^2\) along the outgoing tube, uniformly in the compact label pair. The derivative estimates and exact leading cancellation of \(-ih\omega X^4\,\partial_r f_\epsilon^{\rm rev}\) are those of the previous positive-shift packet proof, with the reverse time sign as in (1). The shifted amplitude residual divided by \(h\) converges, at each fixed \(h\), in the time-integrated squared-amplitude norm on \((X,\xi)\) to the real residual. Indeed the remaining errors are bounded by \(C_h X^{-3/2}\) times polynomial factors in \(\omega X^2\) times \(e^{-c_h\omega X^2}\), and they converge pointwise by the exact transport cancellation. The fixed compact \(\xi\) support and integrable longitudinal majorant permit dominated convergence. Including the fixed \(h^{-1/2}\) Fourier prefactor gives convergence in Hilbert–Schmidt norm, hence in operator norm at this fixed \(h\). The damped packets themselves have the corresponding strong endpoint limits. For every positive shift, superposition of the Gaussian-damped kernel gives a graph-regular source in Hilbert space, since all spatial derivatives have polynomial bounds before its Gaussian factor. Thus the variational Duhamel identity is valid for every \(f\). Let the shift tend to zero first, and use the uniform real residual estimate (13) and its Schur bound. With the terminal packet zero this proves
\[
 \|V(t(r_0),t(r_1))^* \mathcal D_h^{-1}
                         (T_{0,h}f\otimes\phi_n)\|
                        \le C\sqrt h\,\|f\| . \tag{14}
\]

To use (14) from a general compact earlier-escaping cutoff, first propagate backwards to its finite-radius tube beginning at some \(r_0<r_1\). On that finite segment, the regular compact propagation construction with fixed \(n\) and nonzero \(X\) provides a scalar-channel approximation to the actual reversed propagator with norm error \(O(\sqrt h)\). It uses the diagonal effective scalar symbol and the two gap corrections of the preceding regular-flow proof. Its characteristic tube is a compact perturbation of the leading finite segment. Both the local product cutoff in (8) and its initial oscillator projection equal one microlocally on a small enough target tube: the scalar cutoff \(a_0(X)b_0(hD_X-s_0'(X))\) is implemented by \(T_{0,h}\), and the actual initial transverse correction has norm \(O(\sqrt h)\). The compact localization estimate ensures that insertion of this product cutoff has arbitrarily high-order scalar error. Applied to the localized finite initial data, (14) then gives the same \(O(\sqrt h)\) reverse output bound. Finite covering handles any compact supported cutoff \(\chi\) in the earlier-escaping set. Choose one strict reversed time \(r_1<1\) after the escape times of the finitely many patches, and use the exact strict composition and contractivity to extend each patch estimate to that time. For any fixed \(N\) sum the finitely many transverse channels, with a constant allowed to depend on \(N\).

Put \(t_1=c+h(1-r_1)>c\). The critical atom propagation law gives \(Q_c(c+h)=V(c+h,t_1)Q_c(t_1)V(c+h,t_1)^*\), where \(0\le Q_c(t_1)\le1\). Thus
\[
 \boxed{\displaystyle
 \|Q_c(c+h)^{1/2}\mathcal D_h^{-1}(\chi^w\otimes\Pi_N)\|
             \le C_N\sqrt h
 \quad\text{for fixed }N,\quad
  \operatorname{supp}\chi\text{ compact in the earlier-escaping set}. }\tag{15}
\]
This estimate uses reverse loss through the strict incoming record, including its exact propagation law. The shift is removed at each fixed \(h\) before taking the large physical radius limit.

## Consequence for a possible critical entrance

Let \(u(c+h)\) be the bulk component of the transported unit complementary record direction. Its norm tends to one as \(h\downarrow0\). The bulk compression of the critical complementary projection is \(Q_c\), so for any operator \(T\), \(\|T^*u(c+h)\|\le\|Q_c(c+h)^{1/2}T\|\). From (7) and (15), every smooth compact longitudinal cutoff supported away from \(\mathcal S_c\), combined with any fixed finite set of transverse oscillator levels, has vanishing detected norm in the rescaled state \(\mathcal D_h u(c+h)\). Indeed use a finite smooth partition on its compact support into regular and earlier-escape regions. These are the two open sets complementary to \(\mathcal S_c\), by the classical classification.

In particular any subsequential longitudinal semiclassical measure of these fixed transverse projections, when tested on finite phase-space compact supports, is supported on the critical-arrival stable curves. To infer this for scalar pseudodifferential tests, use a smooth cutoff equal to one on the test support and the vanishing cutoff norm just proved. This is a restriction on actual finite-channel entrance states, and it includes the longitudinal zero-position line in the excluded regular set. Remaining mass may leave longitudinal compact sets, may have transverse occupation diverging with the scaling, or may concentrate along the stable curves themselves. Quantitative global tightness and control of the stable-curve concentration at the shrinking quantum scale are still required to determine \(Q_c\) for all inputs.

## Replay

The companion replay reads the pinned actual coupled quartic and fixed-shear critical symbol producers. It verifies the exact autonomous saddle equations and their linearization, the outgoing compactification in (2), the noncaustic leading derivative identity in (10), and the powers in the compact matrix estimate. A finite numerical diagnostic in the reference conformal normalization samples the two regular and earlier-escape regions and the saddle itself. The strict operator norm bounds (7) and (15) follow from the analytical estimates above.
