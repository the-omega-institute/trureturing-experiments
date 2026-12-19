# Critical reverse energy tightness and closure of the complementary record

The previous moving-observable results exclude high-radius phase-space cutoffs in compact portions of the leading reverse-outgoing angular basin. We now obtain a complementary estimate on the actual reverse trajectory from each fixed terminal input. A positive adapted high-energy cutoff is nonincreasing under the actual reverse Hamilton derivative outside the retained outgoing region. Its Weyl form error is integrable at the critical time. This gives high-energy tightness with an anisotropic critical energy weight. In combination with the outgoing basin estimate, this permits a moving logarithmic radius cutoff on the remaining low longitudinal coordinate region. The final partition reduces the possible critical complementary mass to the previously excluded isotropic logarithmic occupation window.

[Actual coupled coefficients](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical outgoing packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Forward crossing and trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)


The two principal previously established estimates consumed here are fixed to their landed manuscripts. The actual high-radius angular-basin estimate is at commit `eb25e9547b5217aa9cff6bf40c30d74564923dd5` (SHA-256 `54e720773714350d67206625d9e80d24511fb5fbeae107768f2279aedba089c8`), and the isotropic logarithmic occupation projection estimate is at `f8562607e2727037f975783a35aae9efe4290cc3` (SHA-256 `636cd25d6341b51890b04ed89854c844e1229d17f3cc797c26bde44ae084fa7c`). The compact anisotropic normalized-action result away from the zero-position line is at commit `c4c5fa2912c3833f15b8eee0dfe4c4c9948214bb`. [Angular basin](https://github.com/the-omega-institute/trureturing-experiments/blob/eb25e9547b5217aa9cff6bf40c30d74564923dd5/experiments/quantum-geometry/radiation-critical-angular-basin/README.md) · [Isotropic logarithmic projection](https://github.com/the-omega-institute/trureturing-experiments/blob/f8562607e2727037f975783a35aae9efe4290cc3/experiments/quantum-geometry/radiation-critical-logarithmic-scale/README.md) · [Bounded normalized-action exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/c4c5fa2912c3833f15b8eee0dfe4c4c9948214bb/experiments/quantum-geometry/radiation-critical-scaled-uncertainty/README.md)

## Actual critical energy scales

Let \(h=t-c>0\), decreasing in the reverse physical clock \(s\), so \(dh/ds=-1\). Use the fixed critical canonical shear, and let \(H_h\) be the full exact reversed physical Weyl symbol in this chart. Its quartic principal at \(h=0\) is nonnegative, with zero only at the pure longitudinal double direction. The critical mixed transverse quadratic and longitudinal slope Hessian are positive for the reversed sign. In the fixed canonical coordinates \((x,\eta,U)\), \(U\in\mathbb R^2\), these properties give
\[
 p_0(x,\eta,U)\ge c\left[x^2(\eta^2+|U|^2)+(\eta^2+|U|^2)^2\right].
 \tag{1}
\]
In fact on the unit sphere the right side vanishes precisely in the two antipodal pure directions, and its quadratic vanishing there is comparable to the definite second variation of \(p_0\). Away from those directions the ratio is bounded below by compactness. The actual first-threshold and mixed-Hessian sign results ensure exactly these hypotheses. Smoothness of the coefficients and the pure opening derivative give \(p_h(1,0,0)=-\kappa h+O(h^2)\) with \(\kappa>0\). Put \(a>0\) for the coefficient of \(x^2\eta^2\) in the fixed critical shear. The analytic increasing physical drift implies that \(\partial_s H_h\) has a positive elliptic principal, and its pure \(x^4\) coefficient at \(h=0\) is \(\kappa\). These statements concern the actual generator and the same fixed positive-drift clock as the earlier critical analysis.

For each instantaneous \(h\) define
\[
 \epsilon=\sqrt h,\quad X=h^{3/4}x,\quad P=h^{1/4}\eta,\quad Q=h^{1/4}U,
 \quad W_\perp=(P,Q).
\]
The longitudinal and transverse Weyl parameters in this time-dependent symbol chart are \(\epsilon^2,\epsilon\), respectively. The chart is used only to express and bound symbols at a fixed \(h\). Time derivatives are always the actual derivatives at fixed physical \((x,\eta,U)\), so no moving-coordinate Schrödinger equation is assumed. Write
\[
 E_0=h^2 H_h=\epsilon^4 H_h,\qquad
 {\cal G}_h=1+X^4+X^2|W_\perp|^2+\epsilon^2|W_\perp|^4.              \tag{2}
\]
Here \(E_0,{\cal G}_h\) denote physical symbols via the displayed coordinate changes. As a polynomial in the instantaneous scaled variables, the quartic of \(E_0\) has coefficients of size
\[
 O(1)X^4,\quad O(\epsilon)X^3W_\perp,\quad
 O(1)X^2 W_\perp^2,\quad O(\epsilon)X W_\perp^3,\quad
 O(\epsilon^2) W_\perp^4 ,
\]
where each notation bounds all individual monomials of the indicated block degrees. The first derivative of the pure slope vanishes at criticality. Its time variation accounts for the \(O(\epsilon)\) coefficient of \(X^3W_\perp\). The pure opening is included in the \(O(1)X^4\) block. The lower mixed cubics are \(O(\epsilon^{3/2})X Q^2\) and \(O(\epsilon^{5/2})P Q^2\), with no pure longitudinal cubic by the exact momentum selection rule. The lower quadratics, linear and constant terms have smaller analogous powers. It follows from (1) and smooth coefficient bounds that, uniformly for small \(h\),
\[
 |E_0|\le C{\cal G}_h,\qquad
 E_0\ge c_1(X^2|W_\perp|^2+\epsilon^2|W_\perp|^4)-C_1 X^4-C_1 .
 \tag{3}
\]
For the lower terms one uses Young's inequality, for example
\(\epsilon^{3/2}|X||Q|^2\le\alpha X^2|Q|^2+C_\alpha\epsilon^3|Q|^2\)
and the last term is absorbed by a small multiple of \(\epsilon^2|Q|^4\) plus a bounded constant. The time variation of the quartic is bounded by \(Ch|z|^4\) in physical variables and can be absorbed into the positive part of (1), except for the explicitly retained \(Ch x^4\).

Write
\(D_0=h^3\partial_s H_h\), with the derivative at fixed physical quadratures. Its quartic scaled blocks have coefficient sizes
\[
 O(1)X^4,\quad O(\epsilon)X^3 W_\perp,\quad O(\epsilon^2) X^2 W_\perp^2,
 \quad O(\epsilon^3)X W_\perp^3,\quad O(\epsilon^4)W_\perp^4 .
 \tag{4}
\]
The lower terms are again smaller. In particular \(|D_0|\le C{\cal G}_h\). The exact Hamilton derivative \(D_s=\partial_s+\{\,\cdot\,,H_h\}\) of \(E_0\) satisfies
\[
                 hD_s E_0=-2E_0+D_0,                               \tag{5}
\]
since \(h^2 H_h\) Poisson commutes with the fixed-time \(H_h\).

For later use, consider the region \(|W_\perp|\ge M_1 |X|\) for a sufficiently large fixed \(M_1\). At large \({\cal G}_h\), (3) gives \(E_0\ge c{\cal G}_h\). After increasing \(M_1\) and taking small \(h\), (4) gives \(D_0\le E_0\) there, so (5) is nonpositive. For detail the quartic bound for \(D_0\) divided by \(X^2|W_\perp|^2+\epsilon^2|W_\perp|^4\) is at most \(C(M_1^{-2}+\epsilon/M_1+\epsilon^2)\). Use \(|W_\perp|\ge M_1|X|\) on the first two blocks and Young's inequality on \(\epsilon^3|X||W_\perp|^3\). Lower terms are absorbed at sufficiently large phase by the same inequalities as (3). Thus the sign holds uniformly on this entire region, including \(X=0\).

## Outgoing angular cutoff and inward energy correction

In a bounded normalized angular chart \(X\ne0\), write \(Y=P/X\), \(Z=Q/X\), and define
\[
 \rho_0=\sqrt{\kappa/a},\quad c_0=\sqrt{a\kappa},\quad
 y=Y/\rho_0,\quad j=Z^TB(h,\epsilon Y)Z/\kappa,\quad
 e=y^2+j-1 .
\]
The actual mixed matrix \(B\) is positive definite uniformly for bounded \(Y\), with \(Y\) derivative \(O(\epsilon)\). Extend it positively in \(Y\) outside a sufficiently large fixed angular window, by a smooth convex interpolation with its limiting definite matrix. The interpolation agrees with the actual \(B\) on all bounded angular supports below. This keeps \(j\ge0\) globally wherever the chart variables are used, without changing any derivative in those supports. The angular relations at a fixed bounded \(Y,Z\) give
\[
 E_0=\kappa X^4 e+O(\epsilon X^4)+O(1+X^3),\qquad
 D_0=\kappa X^4+O(\epsilon X^4)+O(1+X^3).                            \tag{6}
\]
The lower monomials have the smaller powers from (2). All these bounds hold with the differentiated homogeneous angular powers.

Use the leading dimensionless reduced field \(G=(4(1-y^2)-2j,-4yj)\) from the preceding angular basin result. Its positive-root attraction basin in the physical half-plane is \(\Delta=y+1-j/2>0\). In its coordinates \(r=1/\Delta,\ v=j/\Delta,\ u=r-1/2-v/2\),
\[
 G(u^2+v^2)=-16u^2-8v^2,\qquad G r=-8r+4+2v.
\]
The smooth positive remaining-time factor \(T\) on that basin has \(c_0(GT-4yT)=-1\). Concretely,
\[
 T=\frac{r}{4c_0}\int_0^1
          \frac{dq}{\tfrac12(1-q^2)+\tfrac12 v q(1-q)+r q^2}.
\]
Choose fixed constants \(1/2<e_1<e_2<1\), and \(d>0\) small enough that \((1-d)^2>e_2\). On the compact set of \(j\ge0,\ e\le e_2,\ y\ge-d\), the basin separation is strict:
\[
 \Delta=\tfrac12[(y+1)^2-e]
               \ge\tfrac12[(1-d)^2-e_2]>0 .                         \tag{7}
\]
Choose a compact angular exhaustion cutoff \(a_{\rm ang}\) equal to one on a neighborhood of this set, as in the preceding basin proof. Thus it is the product of a nonincreasing cutoff in \(u^2+v^2\) and a nondecreasing cutoff in \(r\) with transition strictly below \(1/4\), with compact support in \(\Delta>0\), and it has strictly signed leading transition derivatives. All constants are now fixed. Take the positive extension of \(T\) on a larger compact neighborhood of its angular support as in that proof.

For the actual variable \(h\) decreasing, put \(\ell=X^{-2}\). The exact angular reduction in the present instantaneous scales satisfies, on fixed compact angular supports,
\[
 \begin{split}
 hD_s(y,j)&=c_0 X^2\,[G(y,j)+O_K(\epsilon+X^{-1})]+O_K(1),\\
 hD_s\ell&=-4c_0 y+O_K(\epsilon+X^{-1})+O_K(\ell).                 \tag{8}
 \end{split}
\]
The explicit derivatives from the shrinking scale have the last terms in these identities. In particular \(h\partial_s y=y/2\) and \(h\partial_s j=j+O_K(h)\) at fixed physical phase in the angular chart. The \(Y\)-dependent matrix has the physical slope \(\epsilon Y=\eta/x\), independent of the explicit time derivative of that ratio. Its explicit coefficient derivative is smooth. The term \(X^{-1}\) absorbs the lower monomials at large \(X\). The leading frozen angular identities and their uniform perturbation estimates follow by the Euler cancellation of the pure transverse quartic in the \(Y\) equation and the exact quadratic fast-rotation cancellation in \(I_B=Z^TBZ\). In particular the fast factor \(1/\epsilon\) multiplies only the \(O(\epsilon)\) remaining angular terms after cancellation. The fixed differentiated coefficient estimates are uniform on the compact chart, including through \(y=0\). These are exactly the actual angular estimates underlying the earlier basin cutoff, with the additional explicit scale derivatives just displayed. Using the time-factor identity,
\[
                 hD_s(\ell T)=-1+O_K(\epsilon+X^{-1}+\ell).
\]
Choose a nonincreasing smooth radial cutoff \(a_\ell(\ell T)\), equal to one near zero and supported below a sufficiently small positive constant. The product
\[
 a_{\rm out}=a_{\rm ang}(y,j) a_\ell(\ell T)
\]
is extended by zero near \(X=0\) and reflected at the other sign of \(X\), using the fixed canonical longitudinal reflection. The two signed charts have disjoint support. All active angular and radial transitions of this product occur at \(X\) large, because \(T\) has a positive lower bound on the angular support. The strictly signed leading transitions and (8) imply
\[
          0\le a_{\rm out}\le1,\qquad D_s a_{\rm out}\ge0           \tag{9}
\]
for sufficiently small \(h\), everywhere in physical phase. In detail, each angular transition has a fixed positive margin after its appropriate decreasing or increasing cutoff sign, of size \(cX^2\) in \(hD_s\), so it dominates the bounded explicit scale derivatives for \(X\) large. The radial derivative is favorable by \(hD_s(\ell T)<-1/2\) there. Let \(\chi=1-a_{\rm out}\). At large \(|X|\) in the bounded angular chart, (7) and the choice of cutoff give
\[
                  \chi>0,\ e\le e_2\quad\Longrightarrow\quad y<-d .
 \tag{10}
\]

Take a smooth nonincreasing \(\theta(e)\) equal to one for \(e\le e_1\) and zero for \(e\ge e_2\). Its support is bounded in \(Y,Z\), because \(j\ge0\) and the positive extension of \(B\) has a uniform eigenvalue lower bound. Use an additional smooth even radial cutoff \(a_x(X)\) equal to one at sufficiently large \(|X|\) and identically zero near \(X=0\). Define the globally smooth adapted energy symbol
\[
        E=E_0+C_* X^4 \theta(e)\,a_x(X),\qquad C_*>\kappa           \tag{11}
\]
with the correction extended by zero near \(X=0\). Increase \(C_*\) if needed by a fixed positive margin. The scalar correction is intended for the near-incoming region in (10). Its extension inside the outgoing region does not affect the subsequent cutoff, which is zero there when the high energy threshold is active.

We show that at sufficiently large \({\cal G}_h\), on \(\chi>0\),
\[
                  E\asymp{\cal G}_h,\qquad D_s E\le0 .             \tag{12}
\]
First on unbounded normalized angles the correction is absent and the claim follows from (3)–(5), with sufficiently large \(M_1\). On the remaining bounded angular set, \({\cal G}_h\asymp 1+X^4\), so at large \({\cal G}_h\) the radial cutoff \(a_x=1\), and the radial factor of \(a_{\rm out}\) is one whenever its angular cutoff is nonzero. By (6), \(E/X^4=\kappa e+C_* \theta(e)+O(\epsilon+X^{-1})\). If \(e\le e_1\), use \(e\ge-1\) and \(C_*>\kappa\). Otherwise \(e>e_1>0\) and the first term is uniformly positive. This proves the comparability.

For the derivative in the same bounded angular region the actual normalized formulas give
\[
 \begin{split}
 hD_s E_0&=\kappa X^4(1-2e+O_K(\epsilon+X^{-1})),\\
 hD_s(X^4)&=X^4[-3+4h\dot x/x],\\
 h\dot x/x&=2c_0 X^2 y+X^2O_K(\epsilon+X^{-1}),\\
 hD_s e&=e+1+c_0 X^2[-8ye+O_K(\epsilon+X^{-1})]+O_K(h).
 \end{split}                                                       \tag{13}
\]
The last identity follows from \(G e=-8ye\), the explicit scale derivative \(h\partial_s e=e+1+O_K(h)\), and the exact perturbed angular equations. On \(\chi>0,\ e\le e_2\) we have \(y<-d\), so \(h\dot x/x<0\) at large \(X\) and small \(h\). On the active derivative support \(e_1\le e\le e_2\), \(hD_s e>0\). Therefore the correction \(C_* X^4\theta(e)\) has log-time derivative bounded above by \(-3C_* X^4\theta(e)\). For \(e\le e_1\) the first line of (13) is bounded above by \((3\kappa+o(1))X^4\), while the correction contributes at most \(-3C_* X^4\). For \(e>e_1\) the first line already has a negative fixed margin since \(2e_1>1\), and the correction if present is nonpositive. The radial \(a_x\) transition is inactive at these large phases. This proves (12) with a fixed large phase threshold, uniformly for sufficiently small \(h\).

## A high adapted energy observable

Let \(a_M(E)\) be a fixed-shape smooth nondecreasing cutoff, zero for \(E\le M\) and one for \(E\ge 2M\), with \(M\ge M_0\). Here \(M_0\) is sufficiently large, depending only on the fixed angular choices. We take
\[
             \beta_{h,M}=\chi\,a_M(E),\qquad b_{h,M}=\beta_{h,M}^2 .
 \tag{14}
\]
All symbols are globally smooth. On the support of \(\chi a_M'(E)\), \({\cal G}_h\ge cM\) because the global upper bound \(|E|\le C{\cal G}_h\) follows from (2) and (11). Thus (12) holds there for \(M_0\) large enough. The angular derivative \(D_s\chi\le0\) holds globally by (9). Hence, in the reverse physical clock,
\[
                       m_{h,M}:=-D_s b_{h,M}\ge0                   \tag{15}
\]
pointwise. We will prove an integrable quantum upper error for the observable energy, uniform in \(M\ge M_0\).

### Uniform derivative estimates in the anisotropic chart

Use the notation \(\partial_X^a\partial_W^b\) for arbitrary derivatives, with \(W=W_\perp\) and \(|b|\) the total order in these three variables. Wherever an energy transition in (14) has nonzero \(\chi\) or one of its derivatives, (12) gives \({\cal G}_h\asymp M\). Thus
\[
 |X|\le CM^{1/4},\quad |W|\le C\epsilon^{-1/2}M^{1/4},
              \quad |X||W|\le CM^{1/2}.
\]
For the polynomial blocks (2) and (4) these inequalities give
\[
 |\partial_X^a\partial_W^b E_0|
   +|\partial_X^a\partial_W^b D_0|
          \le C_{ab}\epsilon^{-a/2}M^{1-(a+|b|)/4} .              \tag{16}
\]
For instance \(\partial_X(X^2W^2)=2X W^2\) is bounded by \(C\epsilon^{-1/2}M^{3/4}\), and \(\partial_W(X^2W^2)=2X^2W\) by \(CM^{3/4}\). Each additional \(X\) derivative costs the displayed \(\epsilon^{-1/2}M^{-1/4}\), and each \(W\) derivative \(M^{-1/4}\). These assertions follow by checking the five quartic block degrees in (2), using the product bound \(|X||W|\) when both factors remain; the smaller coefficients in (4) and lower-degree blocks satisfy the same inequalities. Derivatives above the polynomial degree vanish. The correction in (11) is supported at bounded normalized angles, where every derivative of \(X^4\theta(e)a_x(X)\) has size \(O(X^{4-a-|b|})\) at large \(X\). On an energy transition there, \(X\asymp M^{1/4}\). Thus (16) also holds for \(E\) on relevant energy transitions, through every required derivative order.

The energy cutoff derivatives of positive order accordingly satisfy
\[
 |\partial_X^a\partial_W^b a_M(E)|
     \le C_{ab}\epsilon^{-a/2}M^{-(a+|b|)/4}                       \tag{17}
\]
where they occur in (14). Terms with a derivative of an angular factor are supported in the fixed angular chart at large \(X\); its derivatives of order \(k\) have size \(O(X^{-k})\). If the energy cutoff is nonzero there, then \(X\ge cM^{1/4}\). These two descriptions bound all derivatives of \(b_{h,M}\). In particular its Weyl operator norm is uniformly bounded, as are those for \(\beta_{h,M}\) and its square. To check this assertion in the mixed semiclassical calculus, use the ordinary parameter-one Weyl bounds after dilating the two pairs by their coherent scales. The scaled derivative factors are \(\epsilon\) for \(X,P\) and \(\sqrt\epsilon\) for \(Q\). They absorb the only derivative cost \(\epsilon^{-a/2}\) in (17). The cutoffs themselves are bounded by one.

The nonnegative derivative symbol \(m_{h,M}\) from (15) is a sum of an energy transition part and angularly supported parts. The first energy part comes from (5), without the correction of (11), and has all fixed derivatives bounded on its support by
\[
 C_{ab}\epsilon^{-2-a/2}M^{-(a+|b|)/4}.                           \tag{18}
\]
Indeed \(a_M'\) and its differentiated terms have the extra \(M^{-1}\) factor, while \(-2E_0+D_0\) obeys (16), and \(D_s E_0=h^{-1}(-2E_0+D_0)\). All terms with a derivative of an angular factor, or from the correction in (13), are supported at bounded angles at large \(X\). Their derivatives of order \(k\) have bound
\[
                     C_k\epsilon^{-2}X^{2-k}.                    \tag{19}
\]
Here the normalized frozen angular derivative has size \(X^2\) in \(hD_s\), with uniformly differentiated coefficients from (8). The additional \(h\partial_s\) terms are bounded at fixed normalized angles. The energy cutoff derivative on this support is of order \(X^{-4}\) where nonzero, since \(X\asymp M^{1/4}\) on its transition, and it reduces the correction \(X^4\) times the angular derivative to order two. The lower terms have the same or smaller powers. In (19) the derivatives are understood through the zero extensions and product cutoffs. The conclusions (18)–(19) use the exact rotation cancellation before differentiating, so that no additional \(\epsilon^{-1}\) from a transverse principal rotation remains.

The centered coherent-state Gaussian convolution now gives the following anti-Wick comparison, in operator norm:
\[
 \|m_{h,M}^w-\operatorname{AW}(m_{h,M})\|\le C\epsilon^{-1}.         \tag{20}
\]
For clarity, apply Taylor's second-order remainder and cancel its first moment separately in both pairs. For (18), two \(X\) derivatives cost at most \(\epsilon^{-1}\) in addition to \(\epsilon^{-2}\), but the longitudinal Gaussian variance is \(\epsilon^2\), giving at most \(C\epsilon^{-1}\). Two \(P\) derivatives cost no extra negative power, and the transverse variance for two \(Q\) derivatives is \(\epsilon\), again giving at most \(C\epsilon^{-1}\). The mixed Gaussian covariance is zero in these canonical coordinates. Additional derivatives needed to bound the difference Weyl operator are taken in the parameter-one dilation; they bring the factors \(\epsilon,\sqrt\epsilon\) just used for (17), and do not increase this bound. For (19) all second and higher derivatives lose the order-two growth and are bounded by \(C\epsilon^{-2}\) at \(X\ge1\), so the largest variance \(\epsilon\) gives the same error. The sup bounds are global for these differentiated products, and Taylor's integral covers their smooth extensions near the phase transitions. Thus the difference symbol satisfies the bounded-derivative Weyl estimate uniformly in \(M\). Since \(m_{h,M}\ge0\), its anti-Wick operator is a positive form.

For the exact Weyl commutator in physical time, use that \(H_h=\epsilon^{-4}E_0\). Only the leading Poisson term and third-order Moyal terms occur. If a third-order term has \(l\) longitudinal contractions, its semiclassical coefficient in physical time is bounded by
\[
        C\epsilon^{-4}(\epsilon^2)^l\epsilon^{3-l}
                         =C\epsilon^{-1+l}.
\]
On an energy transition, the product of the two third derivatives of \(E_0\) and \(b_{h,M}\), by (16)–(17), is bounded by \(C\epsilon^{-l/2}M^{-1/2}\). Exactly one \(X\) derivative occurs in each longitudinal symplectic contraction, so \(l\) is the total number of \(X\) derivatives in that product. This proves an operator symbol bound \(C\epsilon^{-1}\). Its additional parameter-one derivative bounds have the same uniform estimate, by differentiating the products and using (16)–(17) again. On the angular support the polynomial derivative has order one in \(X\), and the cutoff derivative order minus three, giving an order-minus-two product with the same coefficient bound and uniform bounded derivatives after dilation. Off these supports the cutoff derivatives vanish. Thus the full Moyal error is bounded by \(C\epsilon^{-1}\) in operator norm, uniformly in \(M\).

Combining (15), (20) and the exact polynomial commutator establishes
\[
       \partial_s b_{h,M}^w+i[H_h^w,b_{h,M}^w]
                                  \le C h^{-1/2}\,1 .             \tag{21}
\]
We used the sign \(m_{h,M}=-D_s b_{h,M}\). This estimate does not require uniform ellipticity of the critical scaled polynomial near \(X=0\); the factors \(\epsilon^{-a/2}\) in (16) explicitly account for that degeneracy.

For a norm readout, the bounded symbols in (14) also have anti-Wick comparison error \(O(\epsilon)\), uniformly in \(M\). This follows from (17) by the same Gaussian Taylor argument, now without the \(\epsilon^{-2}\) from a time derivative. The coherent-state isometry and the compression inequality for a multiplication operator yield
\[
 \|\beta_{h,M}^w v\|^2\le
             \langle v,b_{h,M}^w v\rangle+C\epsilon\|v\|^2 .       \tag{22}
\]

## Reverse propagation and high scaled energy tightness

Fix a strict postcritical terminal time \(b>c\) and \(\eta\) in the physical Hilbert space. Let \(z_h=V(b,c+h)^*\eta\). For two fixed parameters \(0<h<\rho\) sufficiently small, restart the actual reverse evolution at \(z_\rho\). First take the positive imaginary shift of the actual analytic reverse clock on this closed strict interval. Its damped generator has Hermitian components \(C_\delta-i\delta D_\delta\), with \(D_\delta\) having the positive elliptic principal. Let \(z_\delta(s)\) be the variational solution from \(z_\rho\) for increasing reverse physical time. It satisfies
\[
 \|z_\delta(s)\|\le\|z_\rho\|,\qquad
 2\delta\int\langle z_\delta,D_\delta z_\delta\rangle
                                                      \le\|z_\rho\|^2 .
\]
At these fixed endpoints the damping controls
\(\delta\int\|{\cal W}z_\delta\|^2\le C_{h,\rho}\|z_\rho\|^2\) for an elliptic order-two physical oscillator weight. The real coefficient difference \(C_\delta-H_h^w\) is \(O(\delta^2)\) in the degree-four polynomial coefficients. In the energy identity for the bounded order-zero \(b_{h,M}^w\) the damping term is now
\(-\delta(D_\delta b^w+b^wD_\delta)\). Its leading anticommutator symbol \(2d_\delta b\) is nonnegative at sufficiently high phase, since \(b\ge0\); the Gaussian comparison for that degree-four symbol loses only an order-two form at fixed \(h,\rho,M\). The order-zero anticommutator remainder and bounded-phase part have fixed bounds. Thus its contribution to the integrated upper estimate is at most
\(C_{h,\rho,M}\delta\int\langle z_\delta,({\cal W}+1)z_\delta\rangle=O_{h,\rho,M}(\sqrt\delta)\|z_\rho\|^2\).
The real shift correction is smaller, since its commutator has order two with coefficient \(O(\delta^2)\). All these losses tend to zero by Cauchy--Schwarz and the squared-weight integral bound. The chain rule for the observable holds in the oscillator triple, since \(z_\delta\) lies in \(L^2(D({\cal W}))\) with derivative in its dual and the bounded order-zero \(b^w\) and its time derivative act on these scales. These mapping properties follow from the fixed-interval symbol bounds.

Integrate (21) over this reversed interval of length \(\rho-h\) and use (22). Remove the shift at these fixed endpoints by the actual weak reversed boundary and restart. Weak lower semicontinuity of the norm readout gives
\[
 \|\beta_{h,M}^w z_h\|^2
 \le \langle z_\rho,b_{\rho,M}^w z_\rho\rangle
        +C\bigl(\sqrt\rho-\sqrt h+\sqrt h\bigr)\|\eta\|^2
 \le \langle z_\rho,b_{\rho,M}^w z_\rho\rangle+C\sqrt\rho\|\eta\|^2 .
                                                                    \tag{23}
\]
The constant \(C\) is independent of \(h,\rho,M\) in their stated ranges. The shift limits are taken separately on each fixed strict interval. We used \(\int_h^\rho a^{-1/2}da=2(\sqrt\rho-\sqrt h)\). For fixed \(\rho\) the operators \(b_{\rho,M}^w\) tend strongly to zero as \(M\to\infty\). In fact the symbols and their derivatives vanish eventually on every fixed phase compact, have uniform bounded-derivative estimates at fixed \(\rho\), and are uniformly bounded as operators. On a Schwartz vector the assertion follows by splitting off its arbitrarily large oscillator-weight tail, or from the corresponding coherent-state operator and the same bounded-order symbol estimates applied to the far phase part times an inverse oscillator power. Density gives strong convergence on all inputs.

It follows from (23), first taking the double upper limit at \(h\downarrow0\) then \(M\to\infty\) for any fixed \(\rho\), and finally \(\rho\downarrow0\), that
\[
 \boxed{\displaystyle
 \lim_{M\to\infty}\limsup_{h\downarrow0}
             \|\beta_{h,M}^w V(b,c+h)^*\eta\|=0 .}                 \tag{24}
\]
This is actual high adapted energy tightness for every fixed terminal Hilbert vector, on the complement of the outgoing angular cutoff. No rate of decay of the tails of \(\eta\) is assumed.

## Consequence for a critical complementary state

Take the critical record isometry \({\cal U}_c(b)\) and complementary space \({\cal K}_b\) of the already constructed record completion. For \(k_b=P_{{\cal K}_b}(\eta,0)\) with \(\eta\) fixed, let \((\eta_h,f_h)\) be its inverse strict transport to \(c+h\). Then
\[
 |\eta_h\rangle\langle\eta_h|\le \|k_b\|^2 Q_c(c+h).
\]
This follows from the bulk compression formula for the orthogonal projection onto \({\cal K}_{c+h}\). The full strict adjoint inverse of the bulk terminal vector \((\eta,0)\) has bulk part \(z_h\). Its decomposition into this complementary inverse and the range part of the critical isometry gives
\[
 z_h-\eta_h\longrightarrow V(b,c)^*\eta
                                  \quad\text{strongly as }h\downarrow0 .
 \tag{25}
\]
Indeed the range part is sourced by the fixed bulk \(V(b,c)^*\eta\) and the fixed incoming record \(I_{c,b}\eta\). Its inverse strict transport has bulk part equal to the actual forward driven state at \(c+h\). The earlier incoming record on \((c,c+h)\) has vanishing \(L^2\) norm, so by the record isometry its bulk contribution tends to zero. The homogeneous forward contribution tends strongly to its fixed source by diagonal continuity. This proves (25) using the previously established exact causal record concatenation.

For fixed \(M\) the cutoff \(\beta_{h,M}^w\) tends strongly to zero on each fixed physical vector as \(h\downarrow0\). To see this despite the changing scales, for a fixed physical compact the scaled energy \(E\to0\), and the uniformly bounded operator and scaled derivative estimates above apply. More directly, the high cutoff can occur only where \({\cal G}_h\ge cM\), with physical phase radius tending to infinity as \(h\downarrow0\). At fixed \(M>M_0\), multiply its symbol on the composition side by any sufficiently high inverse physical oscillator weight. After the separate semiclassical dilations this product tends uniformly to zero with the finitely many required derivatives, using that support separation. The Weyl composition terms have the same vanishing property by the high-phase cutoff derivative bounds. Equivalently one may check Schwartz vectors via the coherent-state representation with the squeezed longitudinal and transverse widths and the high-energy support, then use the \(O(\sqrt h)\) anti-Wick difference. In physical coordinates those widths have position scale \(h^{-1/4}\) and longitudinal momentum scale \(h^{1/4}\), and transverse widths of order one. For a fixed Schwartz vector the resulting scaled phase norm lies with probability tending to one in \({\cal G}_h\to1\), by the elementary second and fourth Gaussian moment bounds in (2). Thus its positive anti-Wick cutoff readout tends to zero, and so does the Weyl one. Uniform boundedness and density give the assertion for a fixed Hilbert vector. This also applies to any high-\({\cal G}_h\) cutoff below. Accordingly (24)–(25) give the same complementary tail bound for \(\eta_h\).

The outgoing cutoff \(a_{\rm out}\) has angular support in a fixed compact subset of the leading basin \(\Delta>0\), and its radial support can be chosen arbitrarily far into the high critical scale. Enlarge its support slightly within the basin and use the preceding moving-basin estimate. It provides a physical Weyl cutoff equal to one on the support of \(a_{\rm out}\), with
\(\|Q_c(c+h)^{1/2} B_h\|\le C h^{1/4}\).
At the instantaneous scales in (2), the two cutoffs have uniformly bounded angular and radial symbol derivatives on that support. Their operator product differs from their pointwise product by \(o(1)\) in norm, by the ordinary leading Weyl composition estimate with the parameters \(\epsilon^2,\epsilon\). Thus
\[
                        \|a_{\rm out}^w \eta_h\|=O(h^{1/4})+o(1) .
\]
The same conclusion holds if it is multiplied in symbol by a bounded high-\({\cal G}_h\) cutoff with the derivative estimates of (17).

Let \(g_M\) be a fixed-shape smooth high cutoff of \({\cal G}_h\), supported where \({\cal G}_h\ge C_3 M\), equal to one beyond twice that threshold. Choose \(C_3\) large enough that on its support with \(\chi>0\) one has \(E\ge2M\) by (12). Pointwise
\[
          g_M({\cal G}_h)=g_M({\cal G}_h)\,a_{\rm out}
                                   +g_M({\cal G}_h)\,\beta_{h,M}.
\]
The Weyl compositions have errors \(o(1)\) at fixed \(M\) as \(h\downarrow0\). The assertion follows directly from the bounded derivatives (17) for the high-energy transitions of both cutoffs and the angular order-zero derivatives elsewhere. For example in the parameter-one dilations the first nonconstant derivatives of these symbols are \(O(\sqrt\epsilon)\) or smaller, with the same factors for sufficiently many differentiated derivatives; the usual bounded-symbol composition estimate then gives a vanishing norm error. It follows that
\[
 \boxed{\displaystyle
 \lim_{M\to\infty}\limsup_{h\downarrow0}
                    \|g_M({\cal G}_h)^w\,\eta_h\|=0 .}             \tag{26}
\]
The vectors \(P_{{\cal K}_b}(\eta,0)\) considered here are sufficient for the bulk critical atom. If \(Q_c(b)\ne0\), one of them is nonzero. The formulas also extend to their closed linear span by density and contractivity. Equation (26) confines this possible critical complementary mass to bounded anisotropic energy: \(X\) bounded, \(X(P,Q)\) bounded, and \(\epsilon |(P,Q)|^2\) bounded in the cutoff sense. On fixed \(|X|\) away from zero these are the bounded critical longitudinal and transverse windows of the previous normalized-action exclusions. Near \(X=0\) the estimate still allows unbounded \(P,Q\) through its explicit degeneracy. Control of that remaining region is necessary for deciding the full critical atom.

## A compact scaled readout away from the zero line

We first record precisely the compact phase-space exclusion used in the remaining argument. For every fixed smooth compact cutoff \(c_{\rm bnd}(X,P,Q)\) with support in \(|X|\ge d_0>0\),
\[
            \|c_{\rm bnd}^w z_h\|\longrightarrow0                 \tag{27}
\]
for \(z_h=V(b,c+h)^*\eta\) and fixed terminal bulk input \(\eta\).

For the complementary part \(\eta_h\) of (25), the previously proved compact anisotropic exclusion bounds every fixed smooth compact longitudinal semiclassical cutoff on a fixed bounded normalized transverse-action interval. It applies on this support away from \(X=0\). To pass from that result to the full compact symbol \(c_{\rm bnd}\), take a longitudinal cutoff \(c_L(X,P)\) equal to one on a neighborhood of its projected support. Multiplying \(c_{\rm bnd}^w\) by \(c_L^w\) on the input changes it by \(o(1)\) in norm, by the usual separated-support Weyl composition in the longitudinal parameter \(\epsilon^2\). Let \(J_\perp\) be the normalized transverse oscillator energy \(\epsilon\omega_0(2N_\perp+1)\) in the fixed transverse canonical frame. It is the Weyl quantization of a fixed positive quadratic in \(Q\), up to a scalar \(O(\epsilon)\). For every fixed integer \(k\), finite Weyl multiplication by its polynomial power shows
\(\|c_{\rm bnd}^w J_\perp^k\|\le C_k\) uniformly. Therefore with \(\Pi_J\) the projection onto \(J_\perp\le J\),
\(\|c_{\rm bnd}^w(1-\Pi_J)\|\le C_kJ^{-k}\).
The projection commutes with \(c_L^w\). On \(\Pi_J c_L^w\eta_h\) the earlier normalized-action exclusion gives a norm tending to zero at each fixed \(J\). Take \(J\to\infty\) after \(h\to0\). This proves (27) for \(\eta_h\), without requiring a rate for the high transverse-action truncation or a compact action cutoff near the zero line.

For the range part \(z_h-\eta_h\) use its strong limit in (25). On each fixed physical vector, \(c_{\rm bnd}^w\to0\) strongly because the support \(|X|\ge d_0\) moves to physical longitudinal position of size \(h^{-3/4}\). This follows, for example, from the squeezed coherent-state moment bounds and the vanishing Weyl-to-anti-Wick difference as after (25). Uniform boundedness of \(c_{\rm bnd}^w\) then gives the same assertion for the strongly converging range part. This proves (27) for \(z_h\).

We also use (27) for a family of bounded symbols supported in one such fixed compact away from the zero line, with uniformly bounded fixed derivatives there. Choose a fixed \(c_{\rm bnd}=1\) on a neighborhood of their common support. The family of operators equals its composition on the input with this compact cutoff, up to \(o(1)\) in norm, by the uniform semiclassical product estimate. Thus (27) controls the whole family.

## The logarithmic radius observable at low scaled energy

Use log time \(\sigma=-\log h\), increasing as the reverse trajectory approaches the critical reading, so \(d/d\sigma=hD_s\) for physical Hamilton observables. Define the canonical product
\[
                 p=h x\eta=XP
\]
and, for \(X\ne0\), the logarithmic radius combination
\[
 {\cal R}=\log(\sqrt h\,|x|)+2a p
                 =\tfrac14\sigma+\log|X|+2a XP .                  \tag{28}
\]
The exact log-time derivatives, in terms of the current scaled polynomial \(E_0\) of (2) with its instantaneous coefficients, are
\[
 \begin{split}
 hD_s p&=-p+(P\partial_P-X\partial_X)E_0,\\
 hD_s{\cal R}&=-\tfrac12+\frac{\partial_P E_0}{X}
                   +2a[-p+(P\partial_P-X\partial_X)E_0].
 \end{split}                                                       \tag{29}
\]
These follow directly from the physical Hamilton equations and \(dh/ds=-1\). The \(P\partial_P-X\partial_X\) term differentiates only the longitudinal arguments. The transverse bracket does not act on \(p\) or \(\log|x|\).

On the small-\(X\), bounded-\({\cal G}_h\) region with \(\epsilon/X^2\) small, insert the leading mixed polynomial
\[
 E_{\rm lead}=aX^2P^2+X^2 Q^TB_0Q-\kappa X^4 ,
\]
where \(B_0\) is the actual positive definite critical mixed matrix. Its contribution to (29) is exactly
\[
     -\tfrac12-4aX^2Q^TB_0Q+8a\kappa X^4 .
\]
We need a uniform estimate for the remaining terms when \(P,Q\) need not be bounded. Fix \(M\). On \({\cal G}_h\le C_M\) one has \(|X||W_\perp|\le C'_M\) and \(\epsilon |W_\perp|^2\le C'_M\). In particular the first bound gives \(|W_\perp|\le C'_M/|X|\) whenever \(X\ne0\). From the exact critical pure slope double root and the mixed matrix at criticality, the difference \(E_0-E_{\rm lead}\) consists of quartic blocks of the sizes
\[
 \begin{array}{c|ccccc}
 \text{block}&X^4&X^3W_\perp&X^2W_\perp^2&XW_\perp^3&W_\perp^4\\
 \text{coefficient bound}&O(\epsilon^2)&O(\epsilon)&O(\epsilon^2)&
                                       O(\epsilon)&O(\epsilon^2).
 \end{array}
\]
Here the \(X^3W_\perp\) coefficient comes from the \(O(h)\) variation of the physical pure-slope derivative, and the \(X^2W_\perp^2\) variation is \(O(h)\) in physical coefficients, since the shear is fixed. The lower cubics have coefficients \(O(\epsilon^{3/2})X Q^2\) and \(O(\epsilon^{5/2})P Q^2\). The lower quadratics are bounded by \(C(\epsilon X^2+\epsilon^2|X||W_\perp|+\epsilon^3|W_\perp|^2)\), with the linear and constant terms smaller. These are the same exact scales used in (2)–(3).

For the quartic error blocks the effect of \(P\partial_P-X\partial_X\) changes only their numerical powers. On \(|X|\le1,\ |X||W_\perp|\le C'_M\) their respective magnitudes are bounded by \(C_M(\epsilon^2,\epsilon,\epsilon^2,\epsilon/X^2,\epsilon^2/X^4)\). The other derivative in (29), \(\partial_P/X\), is zero on the pure \(X^4\) block. On the \(X^3W_\perp\) block it gives at most \(C\epsilon X^2\), on \(X^2W_\perp^2\) at most \(C\epsilon^2 |X||W_\perp|\), on \(XW_\perp^3\) at most \(C\epsilon |W_\perp|^2\), and on \(W_\perp^4\) at most \(C\epsilon^2 |W_\perp|^3/|X|\). These obey the same small-\(X\) bounds. The \(XQ^2\) cubic has no \(P\) derivative and its first weighted derivative is at most \(C_M\epsilon^{3/2}/|X|\). The \(PQ^2\) cubic, including its \(\partial_P/X\) derivative, gives at most \(C_M\epsilon^{5/2}/|X|^3\). Both are bounded by \(C_M\epsilon\) for \(|X|\ge\sqrt\epsilon\). The lower quadratics, linear and constant terms obey the same bound there, including their nonzero \(\partial_P/X\) contributions. Thus the full exact polynomial satisfies
\[
 hD_s{\cal R}
 =-\tfrac12-4aX^2Q^TB_0Q+8a\kappa X^4
       +O_M\!\left(\epsilon+\frac{\epsilon}{X^2}
                             +\frac{\epsilon^2}{X^4}\right),
 \quad \sqrt\epsilon\le|X|\le1,\quad {\cal G}_h\le C_M .            \tag{30}
\]
The constants in this estimate depend on the fixed energy bound and actual coefficient family. In particular this estimate holds in the intermediate scale where \(P,Q\) are allowed to grow as \(X^{-1}\). It does not use a compact normalized transverse-action window at these small longitudinal coordinates.

All fixed phase derivatives of the log-time derivative in (30) have a uniform size bound \(C_{ab,M}|X|^{-a}\) for \(\partial_X^a\partial_W^b\), in the region where \(\epsilon/X^2\) is bounded and \(X\le1\). This follows by the same explicit polynomial block check, before bounding the monomials. Each \(X\) derivative costs at most \(|X|^{-1}\) in the above bounds, including derivatives on the factor \(1/X\). A derivative in \(W_\perp\) removes one large momentum factor and contributes at most another factor \(|X|\le1\) in those estimates. The positive leading mixed term has the same property by \(|X||Q|\le C'_M\). Terms differentiated beyond their degrees vanish, except derivatives of the explicit \(1/X\), which obey the indicated inverse powers. The observable (28) itself has positive-order derivative bounds \(C_{ab,M}|X|^{-a}\) there, since \(\partial_X{\cal R}=1/X+2aP\), \(\partial_P{\cal R}=2aX\), and its higher derivatives are those of \(\log|X|+2a XP\). The value of \({\cal R}\) need not be bounded, but only derivatives of a fixed smooth cutoff of \({\cal R}\) will be used.

## The decreasing logarithmic threshold

We combine the high adapted energy cutoff with a moving high-\({\cal R}\) cutoff. Fix \(M\ge M_0\). By (12) and the global upper threshold on energy-support transitions, there are fixed constants \(C_M,P_M>0\) such that
\[
 \chi>0,\quad E\le2M
            \quad\Longrightarrow\quad
                          {\cal G}_h\le C_M,\quad |p|\le P_M .       \tag{31}
\]
Indeed for large \({\cal G}_h\), \(E\ge c{\cal G}_h\) on \(\chi>0\), and otherwise \({\cal G}_h\) is bounded by the fixed threshold in that proof. The product estimate for \(p=XP\) is explicit in \({\cal G}_h\). Enlarge \(C_M,P_M\) to allow closed transition supports.

Choose a smooth nondecreasing scalar cutoff \(a_R(v)\), equal to zero for \(v\le0\) and one for \(v\ge1\), with values in \([0,1]\). Fix a number \(d_M>0\) sufficiently small that
\[
 d_M\exp(4a P_M+1)
\]
is below both a small-\(X\) threshold making \(8a\kappa X^4<1/16\) in (30), and the support thresholds of \(a_{\rm out}\) and \(a_x\). Thus on that small \(X\) range, \(\chi=1\) and the correction in (11) is absent. Fix \(T_*>0\) sufficiently large, depending on \(M,P_M\), that
\[
 \exp(-2T_*+4aP_M)
\]
is as small as needed to make the \(\epsilon/X^2\) and \(\epsilon^2/X^4\) errors of (30) below \(1/16\). We may require \(T_*>2aP_M\), so \(|X|\ge\sqrt\epsilon\) on the transition constructed below. Take the remaining small-\(\epsilon\) bound so the \(O_M(\epsilon)\) error is below \(1/16\) as well, shrinking it further if needed to leave a fixed sign margin.

Let \(\rho>0\) be an arbitrarily small fixed initial strict reading with \(\sigma_0=-\log\rho\), chosen so
\[
                T_0=\tfrac14\sigma_0+\log d_M+2aP_M>T_* .
\]
Choose a smooth nonincreasing function \(T_{\rm mov}(\sigma)\) for \(\sigma\ge\sigma_0\), starting exactly at \(T_0\), eventually equal to \(T_*\), with
\(-1/8\le T_{\rm mov}'\le0\).
Such a function can be constructed by a fixed smooth transition over a length proportional to \(1+T_0-T_*\). Only its indicated derivative bound enters the estimates. Define the real bounded physical symbol
\[
 \begin{split}
 \beta_{\rm mov}(h)
  &=\chi\big[a_M(E)+(1-a_M(E))\,
                       a_R({\cal R}-T_{\rm mov}(\sigma))\big],\\
 b_{\rm mov}&=\beta_{\rm mov}^2 .
 \end{split}                                                       \tag{32}
\]
At \(X=0\) extend the \(a_R\) term by zero. This is smooth at every finite momentum because \(\log|X|\to-\infty\) and \(XP\to0\) as \(X\to0\) with fixed \(P\). In the derivative bounds of the product only energy-low regions with bounded scaled product \(XP\) and the explicit transition away from \(X=0\) will enter. Both signs of \(X\) are retained.

The active logarithmic transition has \(\chi>0,\ E\le2M\) and \(0\le{\cal R}-T_{\rm mov}\le1\). By (28) and (31),
\[
 \sqrt\epsilon\exp(T_*-2aP_M)
 \ \le\ |X|\ \le\
          d_M\exp(4aP_M+1).                                       \tag{33}
\]
The lower bound uses \(T_{\rm mov}\ge T_*\). For the upper bound use
\(|X|\le e^{-\sigma/4}\exp(T_{\rm mov}+1+2aP_M)\),
monotonicity \(T_{\rm mov}\le T_0\), and \(\sigma\ge\sigma_0\). The chosen constants make (30) at most \(-1/4\) on this whole transition. The leading transverse term in (30) is nonpositive, by \(B_0>0\). Consequently
\[
 hD_s({\cal R}-T_{\rm mov})\le -1/8
\]
on the logarithmic transition. This statement holds for all \(\sigma\ge\sigma_0\), even when \(\sigma\) is arbitrarily large and \(P,Q\) unbounded. The derivative of the moving scalar threshold is expressly included.

Write \(a=a_M(E)\), \(r=a_R({\cal R}-T_{\rm mov})\) just for the following product differentiation. The bracketed scalar in (32) is \(a+(1-a)r\), and its derivative is \((1-r)D_s a+(1-a)D_s r\). On the contributing support of \(\chi D_s a\), \(D_s E\le0\) by (12), and on the support of \(\chi(1-a)D_s r\) the preceding log-time estimate gives \(D_s r\le0\). Also \(D_s\chi\le0\) by (9). Thus exactly
\[
                         -D_s b_{\rm mov}\ge0                     \tag{34}
\]
everywhere. In particular all cross terms in the product derivative retain the same sign. The cutoffs are nonnegative and bounded by one.

## Uniform quantum error for the moving threshold

We now verify that (21) and both norm comparisons continue to hold for (32), with constants depending on \(M\) and the fixed chosen radius bounds but independent of \(\rho,\sigma,T_0\), and of the length of the moving-threshold interval. This uniformity permits \(\rho\downarrow0\) in the final argument.

Outside the active logarithmic transition every derivative of \(r=a_R({\cal R}-T_{\rm mov})\) vanishes. Therefore any new derivative term of (32) compared with (14) is multiplied by one or more derivatives of \(r\) on a region with \(E\le2M\) and \(\chi>0\), or a boundary point of their support. In that region \({\cal G}_h\le C_M\) by (31). Use the lower bound in (33). The derivatives of \(r\) satisfy
\[
       |\partial_X^a\partial_W^b r|\le
                     C_{ab,M}\epsilon^{-a/2}                        \tag{35}
\]
for every fixed positive derivative order. This follows by the chain rule from the derivative bounds for (28), including \(1/X+2aP\), and \(|X|^{-1}\le C_M\epsilon^{-1/2}\). The argument depends only on the fixed-shape cutoff; the value of its scalar translating parameter \(T_{\rm mov}\) does not affect any derivative. The transition is inside the region where \(\chi=1\), \(a_x=0\), so the angular-cutoff derivatives and the inward correction vanish there. The energy cutoff derivatives on this common support obey (16)–(17) at fixed \(M\), with the same \(\epsilon^{-a/2}\) cost. Even if their transition does not overlap the logarithmic transition, they have the original estimates wherever they occur. Terms in which \(r\) itself is constant are bounded by one and contribute only the previous types. Hence all derivatives of \(\beta_{\rm mov},b_{\rm mov}\) have the same uniform bounded-operator estimates as (17), with constants now allowed to depend on \(M\).

For the symbol \(m_{\rm mov}=-D_s b_{\rm mov}\), its new log-derivative term is supported where \(r\) has a derivative. The exact derivative there is \(h^{-1}a_R'({\cal R}-T_{\rm mov})[hD_s{\cal R}-T_{\rm mov}']\). Its differentiated bounds are
\[
             C_{ab,M}\epsilon^{-2-a/2}                             \tag{36}
\]
by (29)–(30), the polynomial derivative bounds following (30), and \(|T_{\rm mov}'|\le1/8\). Energy derivative terms multiplied by derivatives of \(r\) also obey (36), by (18) and Leibniz's rule on the common supports. Angular derivative terms cannot overlap any derivative of \(r\), by the upper position separation in (33); their old bound (19) is unchanged. All pure energy terms not involving derivatives of \(r\) have their original bounds (18)–(19), including the high-energy support where \(r\) may be zero or one. Thus all new parts have the same anisotropic second derivative costs as previously. The centered Gaussian comparison in the two semiclassical pairs costs at most \(\epsilon^{-1}\) in operator norm when applied to (36): the variance in \(X\) is \(\epsilon^2\), compensating its two extra factors of \(\epsilon^{-1/2}\), and in \(Q\) the variance is \(\epsilon\). Additional parameter-one derivatives preserve this bound as before. By (34) the anti-Wick form of \(m_{\rm mov}\) is nonnegative.

For the finite Moyal remainder, each new derivative product with a derivative of \(r\) is supported on (33), with \({\cal G}_h\le C_M\). The third derivatives of \(E_0\) there obey (16) with \(M\) replaced by the fixed upper bound \(C_M\). The third derivatives of the new observable obey (35). A term with \(l\) longitudinal contractions has exactly \(l\) derivatives in \(X\) over the two factors combined. Its coefficient is \(C\epsilon^{-1+l}\) in physical time. The product costs at most \(C_M\epsilon^{-l/2}\), and the resulting bound is \(C_M\epsilon^{-1}\), including the required additional parameter-one derivatives. The earlier energy and angular products retain their original estimates. Consequently
\[
        \partial_s b_{\rm mov}^w+i[H_h^w,b_{\rm mov}^w]
                                      \le C_M h^{-1/2}\,1 .        \tag{37}
\]
All constants for this inequality are independent of \(\sigma_0,T_0\) and the chosen threshold interpolation satisfying the stated bounds. The smallness and separation choices that define (33) depend only on \(M\), as required.

We state a two-sided norm comparison and product estimate for all bounded symbols just used. Under the parameter-one coherent-state dilation their fixed derivatives of positive order are \(O_M(\sqrt\epsilon)\) or smaller, and their second derivatives are \(O_M(\epsilon)\) or smaller. For example an \(X\) derivative with cost \(\epsilon^{-1/2}\) in (35) gains \(\epsilon\) in that dilation. The same is true for the energy derivatives (17) and angular derivatives. Their Weyl-to-anti-Wick operator difference is \(O_M(\epsilon)\), by the centered Gaussian argument. Write \(P_{\rm coh}=T_{\rm coh}T_{\rm coh}^*\) for the orthogonal projection onto the coherent-state transform range. In the dilated variables the modulus of its integral kernel is bounded by a fixed Gaussian in the phase-space difference, with the fixed normalization of the coherent states. For a bounded symbol \(f\) with first derivative \(O_M(\sqrt\epsilon)\) in these variables, the kernel of \([P_{\rm coh},M_f]\) gains the factor \(C_M\sqrt\epsilon|z-z'|\). Its two Schur integrals are therefore \(O_M(\sqrt\epsilon)\). In particular for real \(f\),
\[
 \operatorname{AW}(f^2)-\operatorname{AW}(f)^2
       =T_{\rm coh}^* M_f(1-P_{\rm coh})M_f T_{\rm coh}
\]
has norm \(O_M(\epsilon)\). For two such symbols the analogous product error is bounded by the product of the corresponding two commutator estimates. The Weyl-to-anti-Wick comparisons then give
\[
 \left\|(f^2)^w-(f^w)^* f^w\right\|=O_M(\epsilon),
 \qquad \|(fg)^w-f^w g^w\|=O_M(\epsilon) .                          \tag{38}
\]
This applies to the real cutoff symbols in (14), (32), their constituent products on the stated supports, and the compact or low physical oscillator cutoffs below. It justifies both directions of the norm comparison, rather than only (22).

Use the actual shifted reverse variational path on each fixed strict interval \([h,\rho]\) as in the proof of (23). The observable \(b_{\rm mov}\) is bounded and smooth on that fixed interval, acting on the oscillator triple. The damping upper loss is bounded by an order-two form times the shift, because the anticommutator product remains nonnegative at high phase. All these estimates at fixed endpoints give vanishing losses as the shift tends to zero, by the same squared-weight integral and Cauchy--Schwarz argument. Integrate (37) and use (38) at both endpoints. Weak lower semicontinuity of the final norm and strict reverse composition yield
\[
 \|\beta_{\rm mov}(h)^w z_h\|^2
 \le\|\beta_{\rm mov}(\rho)^w z_\rho\|^2
                                  +C_M\sqrt\rho\,\|\eta\|^2 .      \tag{39}
\]
The constant includes the endpoint norm comparison errors and is independent of the length of the moving-threshold interval. The convergence of the imaginary shifts is used only on fixed closed strict intervals; the integrable error in (37) is what makes (39) uniform down to arbitrarily small positive \(h\).

## Vanishing of the critical complement

Fix a terminal bulk vector \(\eta\) and its complementary vector \(k_b=P_{{\cal K}_b}(\eta,0)\). We show this vector vanishes. Let \(\varepsilon_{\rm tol}>0\) be arbitrary. First choose a fixed large \(M\) so that the high adapted energy tightness (24) gives
\[
       \limsup_{\rho\downarrow0}
          \|\,[\chi a_M(E)]^w z_\rho\|<\varepsilon_{\rm tol}.
\]
Now fix \(P_M,d_M,T_*\) as above, depending only on this \(M\) and the actual coefficient bounds. At the initial slice \(\rho\), the additional symbol in (32) beyond \(\chi a_M(E)\) is
\[
 \chi(1-a_M(E))a_R\big(\log|X|-\log d_M+2a(p-P_M)\big).
\]
Where it is nonzero \(|p|\le P_M\) by (31), and hence \(|X|\ge d_M\). It is supported in \({\cal G}_h\le C_M\), which on \(|X|\ge d_M\) bounds \(|P|,|Q|\le C'_M/d_M\). The support is therefore a fixed compact scaled phase-space region away from the zero line. At this initial slice the explicitly displayed logarithmic argument has uniform derivatives on that region, independently of \(\rho\). The assertion (27), including its uniform family version, shows that the norm detected by this additional symbol on \(z_\rho\) tends to zero as \(\rho\downarrow0\).

Choose \(\rho\) sufficiently small so that \(T_0>T_*\), all the actual small-parameter sign bounds hold, the initial norm on the right of (39) is at most \(3\varepsilon_{\rm tol}\), and \(C_M\sqrt\rho\|\eta\|^2\le\varepsilon_{\rm tol}^2\). By (39), for every sufficiently small subsequent \(h\), after the moving threshold has reached \(T_*\),
\[
              \|\beta_{\rm mov}(h)^w z_h\|\le C\varepsilon_{\rm tol}.
                                                                    \tag{40}
\]
The numerical constant here can be fixed independently of the choices of \(M,\rho\); their dependent error is already made small in the choice of \(\rho\). After the threshold reaches \(T_*\), the high logarithmic part of \(\beta_{\rm mov}\) is supported where \({\cal G}_h\le C_M\) and
\(|x|\sqrt h\ge\exp(T_*-2aP_M)>0\).
The high energy part has \({\cal G}_h\ge cM>1\). Hence \(\beta_{\rm mov}(h)^w\) tends strongly to zero on each fixed physical vector as \(h\downarrow0\). The squeezed coherent-state argument after (25) proves this directly: for a fixed Schwartz vector the phase-space probability of \(|x|\sqrt h\) exceeding any fixed positive constant tends to zero, as does that of \({\cal G}_h\ge cM>1\), by the Gaussian moment bounds and the physical scaling. The same holds for all fixed Hilbert vectors by uniform boundedness, since the anti-Wick-to-Weyl difference tends to zero. By (25), (40) therefore holds in limsup for the complementary bulk \(\eta_h\) as well:
\[
       \limsup_{h\downarrow0}\|\beta_{\rm mov}(h)^w\eta_h\|
                                   \le C\varepsilon_{\rm tol}.     \tag{41}
\]

We give a complete bounded-symbol partition of the remaining norm. Once the moving threshold is fixed at \(T_*\), define
\[
 \gamma_h=\chi(1-a_M(E))(1-a_R({\cal R}-T_*)).
\]
The symbol definitions give the exact pointwise identity, at every phase point,
\[
                    1=a_{\rm out}+\beta_{\rm mov}+\gamma_h .       \tag{42}
\]
All three symbols yield uniformly bounded operators. For \(\gamma_h\) the logarithmic derivatives can occur only on (33), and its other derivatives have the estimates (17) and the fixed angular bounds. Thus it has the same \(O_M(\epsilon)\) composition and anti-Wick comparison bounds as in (38). The exact identity extends through \(X=0\), where the logarithmic cutoff was defined by zero and \(\chi=1\).

The outgoing term \(a_{\rm out}^w\eta_h\) tends to zero by the earlier angular-basin compression estimate, as after (25). On the support of \(\gamma_h\), (31) gives \({\cal G}_h\le C_M\), \(|p|\le P_M\), and \({\cal R}\le T_*+1\) when \(X\ne0\). Thus
\[
   \sqrt h |x|\le\exp(T_*+1+2aP_M),\qquad
   h(\eta^2+|U|^2)=\epsilon |W_\perp|^2\le\sqrt{C_M}.
\]
The first inequality also holds at \(X=0\). The second is precisely the last, possibly degenerate, term of \({\cal G}_h\) in (2). In particular the physical positive oscillator quadratic \(w_{\rm phys}\) in the original standing-mode chart satisfies \(h w_{\rm phys}\le C_{M,T_*}\) there, since the fixed canonical shear and transverse linear transformation preserve comparability of positive Euclidean quadratic forms. This conclusion includes all the large \(P,Q\) portion near \(X=0\); no compact anisotropic phase assumption has been made in deriving it.

Choose a bounded smooth physical symbol \(\vartheta_h=\vartheta(h w_{\rm phys})\) equal to one on a neighborhood of \(\{h w_{\rm phys}\le C_{M,T_*}\}\), zero outside a slightly larger fixed level. Its Weyl operator is uniformly bounded. In the critical instantaneous scaled chart its derivatives have the same anisotropic dilation bounds used in (38): on its transition \(|X|\le C\sqrt\epsilon,\ |W_\perp|\le C\epsilon^{-1/2}\), so an \(X\) derivative costs at most \(C\epsilon^{-1/2}\), a \(W_\perp\) derivative at most \(C\sqrt\epsilon\), with the corresponding higher quadratic derivative powers. For a general fixed positive quadratic in the physical sheared variables the cross derivatives obey the same bounds by the fixed linear coefficient matrix. Thus (38) and the pointwise support identity give
\(\gamma_h^w=\gamma_h^w\vartheta_h^w+O_{M,T_*}(\epsilon)\).

Let \(W_{\rm phys}=1+N_1+N_2\) be the physical oscillator weight, with Weyl symbol \(w_{\rm phys}\) up to the fixed constant normalization. The earlier isotropic logarithmic occupation theorem states that the spectral projection \(\Pi_h\) onto \(W_{\rm phys}\le\nu_* h^{-1}\log(1/h)\) has critical-complement detected norm tending to zero, in fact to arbitrary powers of \(h\). Therefore \(\|\Pi_h\eta_h\|\to0\). For every fixed integer \(k\), the finite Weyl product of the compact semiclassical symbol \(\vartheta(h w_{\rm phys})\) with the polynomial \((h W_{\rm phys})^k\) gives
\[
                  \|\vartheta_h^w(h W_{\rm phys})^k\|\le C_k .
\]
To see the uniformity, dilate all physical coordinates isotropically by \(\sqrt h\). The resulting Weyl parameter is \(h\), the quadratic symbol and its derivatives have fixed compact support on the left factor, and the polynomial multiplication expansion is finite. All terms are bounded on that compact support, with the positive powers of \(h\). This proves the displayed estimate without a high-energy projection approximation. By the spectral theorem,
\[
 \|\vartheta_h^w(1-\Pi_h)\|
                  \le C_k(\nu_*\log(1/h))^{-k}\longrightarrow0 .
\]
Hence \(\|\gamma_h^w\eta_h\|\to0\), by the support composition and the low oscillator projection estimate. This final step treats the small-\(X\) region using the physical isotropic occupation bound, even when a bounded normalized transverse-action cutoff would be insufficient.

By linearity of physical Weyl quantization, (42) gives an exact operator identity. Combining its two vanishing terms with (41), and using the triangle inequality, yields
\[
             \limsup_{h\downarrow0}\|\eta_h\|
                                     \le C\varepsilon_{\rm tol}.
\]
The tolerance was arbitrary. On the other hand the inverse strict transport of \(k_b\) is isometric in the bulk-plus-record space. Its earlier outgoing record has \(L^2(c,c+h)\) norm tending to zero, so \(\|\eta_h\|\to\|k_b\|\). This forces \(k_b=0\) for every terminal bulk vector \(\eta\). By the bulk compression identity of the critical complement,
\[
                           \boxed{Q_c(b)=0.}                       \tag{43}
\]
The terminal reading \(b\) was arbitrary in the strict neighborhood, since all estimates may be restarted at an arbitrarily small strict reading \(\rho\). Thus (43) holds throughout that neighborhood. The earlier transport law for the full complementary space now gives \({\cal K}_b=\{0\}\): for any \(k_b\) in that space its inverse transported bulk at each strict \(c+h\) has norm bounded by \(\|Q_c(c+h)\|^{1/2}\|k_b\|=0\), while its earlier outgoing record norm tends to zero. The critical forward record isometry is therefore onto, and its canonical additional critical record space is zero. The reverse common-shift boundary has strong Hilbert norm convergence at the critical reading by the established squeeze criterion when \(Q_c=0\). Strict trace loss into the already specified ordinary incoming and outgoing records remains part of the evolution.

All assertions here concern the actual two-standing polynomial on its first short strict drift neighborhood, with the exact canonical time crossing and physical records developed for that model. The conclusion uses the full previous normalized-action exclusion, the isotropic logarithmic occupation estimate, and the actual outgoing-basin operator estimate. It does not rely on an arbitrary cutoff of the leading comparison model or on conservation of the bulk norm across the strict radiative region.

## Joint strong boundary convergence on compact time squares

Equation (43) also yields joint strong convergence of the analytic lower-shift propagators and their adjoints on each compact ordered time square in the established crossing neighborhood. To state the conclusion, let \(I\) be a compact real clock interval contained in the neighborhood where the incoming subcritical endpoint and the first strict postcritical record evolution have been established, and let \(U_\delta(t,s)\) be the physical lower-shift variational contractions for \(s\le t\), including their exact shifted composition. Then for each fixed vector \(\psi\),
\[
 \lim_{\delta\downarrow0}
 \sup_{\substack{s,t\in I\\s\le t}}
 \left(\|(U_\delta(t,s)-V(t,s))\psi\|
       +\|(U_\delta(t,s)^*-V(t,s)^*)\psi\|\right)=0.                \tag{44}
\]
Here \(V\) is the actual real bulk contraction cocycle, with the identity on the diagonal.

First, prior strong lower-shift convergence in the forward direction, the strict reverse norm saturation, and the unitary subcritical endpoint give pointwise strong convergence of both directions on their corresponding intervals. The new \(Q_c=0\) gives the strong critical reverse boundary by the already established one-sided norm squeeze. For a fixed pair across \(c\), multiply the two shifted factors at \(c\). They are contractions, and each factor and adjoint converges strongly by the just-listed results. Their ordered products give the strong forward and adjoint limits for that fixed pair. Together with exact forward composition, this gives pointwise strong convergence in both directions on the whole ordered square.

For completeness, the upgrade to uniform joint convergence only uses contractions, composition and a fixed-vector estimate near the diagonal. For any physical finite-occupation vector \(\phi\), the polynomial generators \(A(t-i\delta)\) and their adjoints applied to \(\phi\) have norms uniformly bounded on \(I\) for all sufficiently small shifts. Duhamel applied to the constant comparison path \(\phi\), and to the reversed adjoint comparison path, gives
\[
 \|U_\delta(t,s)\phi-\phi\|
    +\|U_\delta(t,s)^*\phi-\phi\|\le C_{\phi,I}|t-s|.
\]
These paths are in the common oscillator form domain and their residuals are continuous Hilbert vectors, so the ordinary variational Duhamel identity applies. By contractivity and density of finite-occupation vectors, both diagonal differences tend uniformly to zero as \(|t-s|\to0\) for any fixed Hilbert vector, uniformly in \(\delta\). Taking the pointwise strong limits gives the same property for \(V,V^*\).

To obtain joint uniform convergence in the forward direction for a fixed \(\psi\), choose a finite time mesh of \(I\) with maximum spacing \(m\). Given \(s\le t\), choose the mesh point \(s_i\le s\) nearest from below. By composition,
\(\|(U_\delta(t,s_i)-U_\delta(t,s))\psi\|
       \le\|(U_\delta(s,s_i)-1)\psi\|\);
the same holds for \(V\). These errors tend uniformly to zero as \(m\to0\). Choose \(t_j\le t\) nearest from below, so \(t_j\ge s_i\). Compare
\(U_\delta(t,s_i)=U_\delta(t,t_j)U_\delta(t_j,s_i)\)
to the corresponding product for \(V\); this is valid also when \(t_j=s_i\). The middle difference at the finitely many mesh pairs tends to zero by pointwise strong convergence. The remaining short factor is applied to one of the finitely many fixed limit vectors \(V(t_j,s_i)\psi\). Its difference from the identity tends to zero with the mesh width, uniformly in the shift, by the fixed-vector diagonal estimate. Thus one first chooses the mesh for the short-factor errors on finitely many vectors and then takes \(\delta\to0\) at the mesh pairs.

To make this last mesh choice explicit without a dependence of the vector collection on a shrinking mesh, the limit cocycle \(V(t,s)\psi\) is jointly norm-continuous on the compact ordered square. Source continuity follows from composition and the uniform fixed-vector diagonal estimate. Target right-continuity follows by applying the diagonal estimate to the fixed vector \(V(t,s)\psi\), and target left-continuity follows from weak joint continuity and the continuous norm supplied by the established forward trace balance at the strict and crossing times, together with unitarity on the incoming interval. Thus the set of these limit vectors is compact. The diagonal estimate is uniform on this compact set by a finite vector net and contraction bounds. This proves the finite mesh argument with arbitrarily small \(m\).

The same proof in reversed coordinates applies to the propagator \(U_\delta(-s,-t)^*\) and its limit on the reflected interval. Its norm continuity on fixed vectors uses the strict reverse record norm balance, the just-proved absence of a critical norm atom, and the incoming unitary factorization. This gives the adjoint part of (44), with the same compact-square quantifiers. It also shows that the real cocycle is jointly strongly continuous in both the operator and adjoint variables. The convergence refers to the bulk contraction propagators. The ordinary strict incoming and outgoing record intensities need not vanish.

## Replay

The replay checks the exact leading logarithmic cancellation in (29), the affine angular identity and \(G e=-8ye\), and the mixed Weyl and Gaussian scaling powers with rational arithmetic. It uses the pinned coefficient producers of the actual full sheared polynomial, evaluating all lower rows as well as the quartic. The physical reverse coefficient derivative is taken at fixed physical polynomial arguments before applying the \(E_0,D_0\) scalings. This checks the sign of the actual adapted energy derivative and the remaining logarithmic derivative at points with unbounded scaled \(P,Q\).

Run with the pinned sibling coefficient sources or with explicit paths.

```sh
python ch39-radiation-critical-complement-energy.py \
  --annular ../radiation-critical-high-radius-escape/ch39-radiation-critical-high-radius-escape.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py
```

The actual annular source is pinned at commit `bad2946c790775b88ef4d7d8ef95810d02ef0ff8` with script SHA-256 `7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7`. [Pinned annular coefficient producer](https://github.com/the-omega-institute/trureturing-experiments/blob/bad2946c790775b88ef4d7d8ef95810d02ef0ff8/experiments/quantum-geometry/radiation-critical-high-radius-escape/ch39-radiation-critical-high-radius-escape.py)

All exact assertions passed. The actual adapted energy sample with \(e_1=0.65,\ e_2=0.8,\ C_*=1.5\kappa\), \(\epsilon=0.001,0.00025\), \(X=10,100,10^5\), and eleven retained angular test points had 132 negative adapted log-time energy derivatives. Their greatest ratio to \(\kappa X^4\) was less than \(-0.99091\), and their least adapted energy ratio exceeded \(0.77969\). The 16 high-energy degenerate-axis samples, including \(X=0\) and scaled momenta of order \(\epsilon^{-1/2}\), had maximal \(D_0/E_0<0.001234\). The 36 small-\(X\) logarithmic samples used \(\epsilon=10^{-6},10^{-8}\), \(|X|/\sqrt\epsilon=10,30,100\), and bounded products \(XP,XQ\), so their scaled momenta grow as \(X\) decreases. Their greatest log-time derivative of \({\cal R}\) was below \(-0.49989\), and after the permitted threshold speed it remained below \(-0.37489\). These finite diagnostics supplement the analytical form estimates and complete partition closure.
