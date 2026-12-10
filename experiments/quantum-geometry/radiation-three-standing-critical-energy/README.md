# High adapted energy tightness for the actual three-standing radiation crossing

The full reverse polynomial with three standing radiation modes has a unique critical ray, a definite five-dimensional normal Hessian and positive analytic drift. These imply tightness of the anisotropic energy scale
\[
 1+X^4+X^2|(P,Q)|^2+\epsilon^2|(P,Q)|^4
\]
for its possible critical complementary record vectors. The actual angular cutoff must use the complete transverse part of the scaled polynomial. Its fast transverse Poisson bracket then vanishes also for the new mixed and cubic terms. The proof transfers the strict angular sign into an integrable quantum estimate and controls all unbounded transverse actions in this energy scale.

The proof uses the exact critical geometry, the strict driven scattering theorem, and the compact critical exclusion. The two-standing calculation supplies the starting observable. [Exact critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/dab1edcd24c9244edcf59c6c8d5d2a1feecf3411/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md) · [Positive discounted drift](https://github.com/the-omega-institute/trureturing-experiments/blob/95f6b6c558282044398b4bb7ae2e487d275ad83b/experiments/quantum-geometry/radiation-three-standing-positive-drift/README.md) · [Strict driven records](https://github.com/the-omega-institute/trureturing-experiments/blob/10a0d3ecb724bfd06711c221c1fb4e113f76177f/experiments/quantum-geometry/radiation-three-standing-driven-records/README.md) · [Compact critical exclusion](https://github.com/the-omega-institute/trureturing-experiments/blob/6b5ad7e29afda4b1131614eaf366285338ecd906/experiments/quantum-geometry/radiation-three-standing-critical-compact/README.md)

## Actual critical energy scales

Let \(h=t-c>0\), decreasing in the reverse physical clock \(s\), so \(dh/ds=-1\). Use the fixed critical canonical shear, and let \(H_h\) be the full exact reversed physical Weyl symbol in this chart. Its quartic principal at \(h=0\) is nonnegative, with zero only at the pure longitudinal double direction. The critical mixed transverse quadratic and longitudinal slope Hessian are positive for the reversed sign. In the fixed canonical coordinates \((x,\eta,U)\), \(U\in\mathbb R^4\), these properties give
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
where each notation bounds all individual monomials of the indicated block degrees. The first derivative of the pure slope vanishes at criticality. Its time variation accounts for the \(O(\epsilon)\) coefficient of \(X^3W_\perp\). The pure opening is included in the \(O(1)X^4\) block. The full cubic polynomial is retained. In the fixed affine displacement of the critical normal form, the \(x^3\) and \(x^2\)-linear normal coefficients are \(O(h)\), at the critical reading having been eliminated by the joint odd/even symmetry and the displacement. The cubic terms after scaling therefore have the bounds
\[
 O(\epsilon^{3/2})X^3,\quad
 O(\epsilon^{5/2})X^2 W_\perp,\quad
 O(\epsilon^{3/2})XW_\perp^2,\quad
 O(\epsilon^{5/2}) W_\perp^3 .
\]
These include every term mixing the two transverse pairs. Even the larger unshifted \(O(\sqrt\epsilon) X^2 W_\perp\) bound is sufficient for the energy and derivative estimates below, by Young's inequality. The lower quadratics, linear and constant terms have smaller analogous powers. It follows from (1) and smooth coefficient bounds that, uniformly for small \(h\),
\[
 |E_0|\le C{\cal G}_h,\qquad
 E_0\ge c_1(X^2|W_\perp|^2+\epsilon^2|W_\perp|^4)-C_1 X^4-C_1 .
 \tag{3}
\]
For the lower terms one uses Young's inequality, for example
\(\epsilon^{3/2}|X||Q|^2\le\alpha X^2|Q|^2+C_\alpha\epsilon^3|Q|^2\)
and the last term is absorbed by a small multiple of \(\epsilon^2|Q|^4\) plus a bounded constant. The time variation of the quartic is bounded by \(Ch|z|^4\) in physical variables and can be absorbed into the positive part of (1), except for the explicitly retained \(Ch x^4\).

Write \(D_0=h^3\partial_s H_h\), with the derivative at fixed physical quadratures. Its quartic scaled blocks have coefficient sizes
\[
 O(1)X^4,\quad O(\epsilon)X^3 W_\perp,\quad O(\epsilon^2) X^2 W_\perp^2,
 \quad O(\epsilon^3)X W_\perp^3,\quad O(\epsilon^4)W_\perp^4 .
 \tag{4}
\]
For the derivative the cubic \(x^3\) contributes \(O(\epsilon^{3/2})X^3\), the \(x^2\)-normal row \(O(\epsilon^{5/2})X^2W_\perp\), the single-\(x\) row \(O(\epsilon^{7/2})XW_\perp^2\), and the purely normal row \(O(\epsilon^{9/2})W_\perp^3\). In particular \(|D_0|\le C{\cal G}_h\). The exact Hamilton derivative \(D_s=\partial_s+\{\,\cdot\,,H_h\}\) of \(E_0\) satisfies
\[
                 hD_s E_0=-2E_0+D_0,                               \tag{5}
\]
since \(h^2 H_h\) Poisson commutes with the fixed-time \(H_h\).

For later use, consider the region \(|W_\perp|\ge M_1 |X|\) for a sufficiently large fixed \(M_1\). At large \({\cal G}_h\), (3) gives \(E_0\ge c{\cal G}_h\). After increasing \(M_1\) and taking small \(h\), (4) gives \(D_0\le E_0\) there, so (5) is nonpositive. For detail the quartic bound for \(D_0\) divided by \(X^2|W_\perp|^2+\epsilon^2|W_\perp|^4\) is at most \(C(M_1^{-2}+\epsilon/M_1+\epsilon^2)\). Use \(|W_\perp|\ge M_1|X|\) on the first two blocks and Young's inequality on \(\epsilon^3|X||W_\perp|^3\). Lower terms are absorbed at sufficiently large phase by the same inequalities as (3). Thus the sign holds uniformly on this entire region, including \(X=0\).

## Outgoing angular cutoff and inward energy correction

In a bounded normalized angular chart \(X\ne0\), write \(Y=P/X\), \(Z=Q/X\), and define
\[
 \rho_0=\sqrt{\kappa/a},\quad c_0=\sqrt{a\kappa},\quad
 y=Y/\rho_0,\quad \ell=X^{-2}.
\]
Use the complete energy angular function, at each sign of \(X\),
\[
 F_h(Y,Z,\ell)=X^{-4}E_0(X,XY,XZ),\quad
 j=\frac{F_h(Y,Z,\ell)-F_h(Y,0,\ell)}{\kappa},\quad e=y^2+j-1.
\]
The sign of \(X\) is fixed on each chart, including in the odd lower-degree monomials. For bounded \(Y,Z\) and large \(|X|\), \(j=B_0(Z)/\kappa+O(\epsilon+|X|^{-1})\), with every fixed angular derivative and powers of \(\ell\partial_\ell\) satisfying the same estimate for the error. Here \(B_0\) is the fixed positive definite quadratic on both transverse pairs from the critical Hessian. The exact fast transverse term in the Hamilton derivative is zero, since \(F_{h,Z}=\kappa j_Z\). This uses the actual complete polynomial, including the linear, cubic and quartic transverse contributions. Keeping only a quadratic rotation would leave an uncontrolled fast derivative from \(xU^3\).

For the global angular symbols extend \(j\) smoothly by the positive quadratic \(B_0(Z)/\kappa\) outside fixed large angular boxes in \(Y,Z\). Use a smooth interpolation, with values in \([0,1]\) for its weight, and retained angular derivatives in a smaller box. Its error there and on the transition boxes is \(O(\epsilon+|X|^{-1})\). The leading quadratic provides global comparability with \(|Z|^2\) up to a small negative additive allowance. Consequently the supports of all functions below relating to the compact angular basin or to \(e\le e_2\) are confined to a fixed inner box when the outer boxes are sufficiently large. Choose their fixed margins first, then small \(\epsilon\) and large position. Add a fixed radial guard, with interpolation taking the positive limiting quadratic for bounded \(|X|\), when using the correction in the region of its radial transition. All derivatives on actual angular transitions in the large-\(|X|\) construction use the exact \(j\). The angular basin cutoff can be extended to a small fixed negative \(j\) neighborhood with a low-\(j\) guard, by the strict transition margins established in the compact three-mode result. The guard is inactive for actual retained \(j\). The angular relations at a fixed bounded \(Y,Z\) give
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
Choose fixed constants \(1/2<e_1<e_2<1\), and \(d>0\) small enough that \((1-d)^2>e_2\). On the compact set of \(j\ge-\gamma,\ e\le e_2,\ y\ge-d\) for a fixed sufficiently small \(\gamma>0\), the basin separation is strict:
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
The scale derivatives at fixed physical phase are \(h\partial_s Y=Y/2\), \(h\partial_s Z=Z/2\), \(h\partial_s\ell=3\ell/2\). Differentiating the coefficients of \(F_h\) at fixed \(Y,Z,\ell\) after the explicit scaling gives \(O(\epsilon+|X|^{-1})\) in the transverse remainder, since the original coefficients are smooth and the monomial scaling powers are fixed. Thus \(h\partial_s j=j+O(\epsilon+|X|^{-1})\). For the Poisson part, the exact equations in the instantaneous scales are
\[
 \frac{h\{Y,H_h\}}{X^2}=-4F_h+Z\cdot F_{h,Z}+2\ell F_{h,\ell},
 \quad
 \frac{h\{Z,H_h\}}{X^2}=\epsilon^{-1}\mathbb J F_{h,Z}-F_{h,Y}Z,
 \quad
 h\{\ell,H_h\}=-2F_{h,Y}.
\]
In \(h D_s j\) the fast bracket cancels exactly, before differentiation, and \(Z\cdot j_Z=2j+O(\epsilon+|X|^{-1})\). This proves (8) with all the differentiated angular bounds appearing there. The time-factor identity gives
\[
                 hD_s(\ell T)=-1+O_K(\epsilon+|X|^{-1}+\ell).
\]
Choose a nonincreasing smooth radial cutoff \(a_\ell(\ell T)\), equal to one near zero and supported below a sufficiently small positive constant. The product
\[
 a_{\rm out}=a_{\rm ang}(y,j) a_\ell(\ell T)
\]
is extended by zero near \(X=0\) and constructed at the other sign of \(X\) using the fixed canonical longitudinal reflection of the full polynomial. This reflection changes the signs of odd longitudinal rows, which are included in the same coefficient estimates. The two position charts have disjoint support. All active angular and radial transitions of this product occur at \(X\) large, because \(T\) has a positive lower bound on the angular support. The strictly signed leading transitions and (8) imply
\[
          0\le a_{\rm out}\le1,\qquad D_s a_{\rm out}\ge0           \tag{9}
\]
for sufficiently small \(h\), everywhere in physical phase. In detail, each angular transition has a fixed positive margin after its appropriate decreasing or increasing cutoff sign, of size \(cX^2\) in \(hD_s\), so it dominates the bounded explicit scale derivatives for \(X\) large. The radial derivative is favorable by \(hD_s(\ell T)<-1/2\) there. Let \(\chi=1-a_{\rm out}\). At large \(|X|\) in the bounded angular chart, (7) and the choice of cutoff give
\[
                  \chi>0,\ e\le e_2\quad\Longrightarrow\quad y<-d .
 \tag{10}
\]

Take a smooth nonincreasing \(\theta(e)\) equal to one for \(e\le e_1\) and zero for \(e\ge e_2\). Its support is bounded in \(Y,Z\), because the extended \(j\) agrees with the definite quadratic up to a bounded small additive allowance on the large-radius support. Use an additional smooth even radial cutoff \(a_x(X)\) equal to one at sufficiently large \(|X|\) and identically zero near \(X=0\). Define the globally smooth adapted energy symbol
\[
        E=E_0+C_* X^4 \theta(e)\,a_x(X),\qquad C_*>\kappa(1+\gamma). \tag{11}
\]
with the correction extended by zero near \(X=0\). Increase \(C_*\) if needed by a fixed positive margin. The scalar correction is active in the near-incoming region in (10). Its extension inside the outgoing region does not affect the subsequent cutoff, which is zero there when the high energy threshold is active.

We show that at sufficiently large \({\cal G}_h\), on \(\chi>0\),
\[
                  E\asymp{\cal G}_h,\qquad D_s E\le0 .             \tag{12}
\]
First on unbounded normalized angles the correction is absent and the claim follows from (3)–(5), with sufficiently large \(M_1\). On the remaining bounded angular set, \({\cal G}_h\asymp 1+X^4\), so at large \({\cal G}_h\) the radial cutoff \(a_x=1\), and the radial factor of \(a_{\rm out}\) is one whenever its angular cutoff is nonzero. By (6), \(E/X^4=\kappa e+C_* \theta(e)+O(\epsilon+X^{-1})\). If \(e\le e_1\), use \(e\ge-1-\gamma\) and \(C_*>\kappa(1+\gamma)\). Otherwise \(e>e_1>0\) and the first term is uniformly positive. This proves the comparability.

For the derivative in the same bounded angular region the actual normalized formulas give
\[
 \begin{split}
 hD_s E_0&=\kappa X^4(1-2e+O_K(\epsilon+X^{-1})),\\
 hD_s(X^4)&=X^4[-3+4h\dot x/x],\\
 h\dot x/x&=2c_0 X^2 y+X^2O_K(\epsilon+X^{-1}),\\
 hD_s e&=e+1+c_0 X^2[-8ye+O_K(\epsilon+X^{-1})]+O_K(\epsilon+|X|^{-1}).
 \end{split}                                                       \tag{13}
\]
The last identity follows from \(G e=-8ye\), the explicit scale derivative \(h\partial_s e=e+1+O_K(\epsilon+|X|^{-1})\), and the exact perturbed angular equations. On \(\chi>0,\ e\le e_2\) we have \(y<-d\), so \(h\dot x/x<0\) at large \(X\) and small \(h\). On the active derivative support \(e_1\le e\le e_2\), \(hD_s e>0\). Therefore the correction \(C_* X^4\theta(e)\) has log-time derivative bounded above by \(-3C_* X^4\theta(e)\). For \(e\le e_1\) the first line of (13) is bounded above by \(((3+2\gamma)\kappa+o(1))X^4\), while the correction contributes at most \(-3C_* X^4\). For \(e>e_1\) the first line already has a negative fixed margin since \(2e_1>1\), and the correction if present is nonpositive. The radial \(a_x\) transition is inactive at these large phases. This proves (12) with a fixed large phase threshold, uniformly for sufficiently small \(h\).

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

Use the notation \(\partial_X^a\partial_W^b\) for arbitrary derivatives, with \(W=W_\perp\) and \(|b|\) the total order in these five variables. Wherever an energy transition in (14) has nonzero \(\chi\) or one of its derivatives, (12) gives \({\cal G}_h\asymp M\). Thus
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
where they occur in (14). Terms with a derivative of an angular factor are supported in the fixed angular chart at large \(X\); its derivatives of order \(k\) have size \(O(X^{-k})\). If the energy cutoff is nonzero there, then \(X\ge cM^{1/4}\). These two descriptions bound all derivatives of \(b_{h,M}\). In particular its Weyl operator norm is uniformly bounded, as are those for \(\beta_{h,M}\) and its square. To check this assertion in the mixed semiclassical calculus, use the ordinary parameter-one Weyl bounds after dilating the three pairs by their coherent scales. The scaled derivative factors are \(\epsilon\) for \(X,P\) and \(\sqrt\epsilon\) for \(Q\). They absorb the only derivative cost \(\epsilon^{-a/2}\) in (17). The cutoffs themselves are bounded by one.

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

Extend the forward critical bulk-plus-record map to the full incoming record space by density. For input records supported after a strict reading \(a>c\), concatenate the critical homogeneous isometry on \([c,a]\) with the strict driven unitary on \([a,b]\) and retain the earlier outgoing record as a separate component. The strict cocycle makes these maps agree as \(a\) decreases. The isometry extends to all incoming records by their \(L^2\) density. Denote the resulting critical isometry by \({\cal U}_c(b)\) and the orthogonal complement of its range by \({\cal K}_b\). For \(k_b=P_{{\cal K}_b}(\eta,0)\) with \(\eta\) fixed, let \((\eta_h,f_h)\) be its inverse strict transport to \(c+h\). Then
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

## Replay

The replay checks the mixed-scale derivative exponents in (16) and the third Moyal bounds with rational arithmetic. It reconstructs the full reversed Weyl polynomial from the pinned critical compact replay, samples both longitudinal ends and both transverse pairs, and tests the signs in (12)–(13) at strict offsets \(10^{-12},10^{-14},10^{-16}\). It checks 96 deterministic samples. The smallest sampled normalized negative derivative is approximately \(0.6990728908\). The uniform estimates (21) and (26) use the written proof.

Run with Python and mpmath. The default source paths use the published sibling directories. The explicit sources can be supplied as follows.

```sh
python ch39-radiation-three-standing-critical-energy.py \
  --compact ../radiation-three-standing-critical-compact/ch39-radiation-three-standing-critical-compact.py \
  --flow ../radiation-three-standing-projective-flow/ch39-radiation-three-standing-projective-flow.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --three ../radiation-three-standing-threshold-obstruction/ch39-radiation-three-standing-threshold-obstruction.py \
  --endpoint ../radiation-three-standing-incoming-endpoint/ch39-radiation-three-standing-incoming-endpoint.py \
  --critical-seeds ../radiation-three-standing-critical-geometry/critical-seeds.json
```
