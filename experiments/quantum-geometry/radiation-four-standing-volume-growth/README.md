# Particle density growth at the four-standing radiation contacts

The periodic exact radiation trace has a contact near the positive turning point of its universal large-amplitude profile. The contact has a positive second derivative of the momentum primitive. The resulting material compression exceeds the initial geometric expansion for every sufficiently large amplitude on the four-standing critical lines. In the actual local marked Einstein–Euler development, this prevents positive periodic spacelike material graphs with homogeneous volume density at or above the initial value.

## The turning point at finite amplitude

Use the normalized ray coordinates of the large-amplitude trace, with prescribed even shape \(u=A U\) and momentum \(p=A P\), where \(A>0\) is the amplitude. Move the minimum of \(U\) to zero by a half-period translation if necessary. Put
\[
 \begin{aligned}
 L&=A U''(0),& S(\theta)&=\sqrt X e^{-u(\theta)},\\
 B&=\sqrt L S(0),& s&=\sqrt L\theta,\\
 r&=p-\tfrac32\int_0^\theta p(v)u'(v)\,dv,&
 V&=p^2+S^2\big(\tfrac{21}{4}(u')^2-3u''\big),\\
 y&=r-w,&g&=y^2-V-9 .
 \end{aligned}
\]
Primes on the unscaled fields denote derivatives with respect to \(\theta\). The unique periodic negative trace satisfies \(y\ge1\) for sufficiently large \(A\). In the exact scalar equation
\[
 g=R(S^2(w')^2/36)-9,\qquad R(z)=12\ell-3\ell^{-2},
 \qquad z=\ell^2-\ell^{-1},
\]
the constitutive function \(R\) has \(R(0)=9,\ R'(0)=6\), and is strictly increasing. Hence \(g\ge0\) everywhere and
\[
 |w'|=Q(\theta,g)\sqrt{g},\qquad Q(\theta,0)=\frac{\sqrt6}{S(\theta)}
                                                               \tag{1}
\]
almost everywhere, for a smooth positive function \(Q\) near \(g=0\). [Periodic ray traces](https://github.com/the-omega-institute/trureturing-experiments/blob/173764a4d44e05dee348197092b8ab8eb14d0073/experiments/quantum-geometry/radiation-four-standing-periodic-trace/README.md)

The uniform large-amplitude profile gives \(Y_A(s)=y(s/\sqrt L)/B\to Y(s)\) locally uniformly, where \(Y\) is positive and has a unique maximum on the positive half-line at
\[
 s_*=\sqrt{11/7},\qquad Y(s_*)=(\sqrt{21}/2)e^{-11/14}.
\]
Write \(E(s)=e^{-s^2/2}\) and \(V_\infty(s)=E(s)^2(21s^2/4-3)\). We shall also use
\[
 V(s/\sqrt L)/B^2\longrightarrow V_\infty(s)
                        \quad\text{in }C^2_{\rm loc}.
                                                               \tag{2}
\]
Indeed the Taylor expansions of the smooth finite cosine profiles give \(u(s/\sqrt L)-u(0)\to s^2/2\) with convergence of derivatives through order four on compact \(s\)-intervals. The quantities \(u'/\sqrt L\) and \(u''/L\) converge to \(s\) and \(1\) in \(C^2\) in the scaled variable. All derivatives of \(p,r\) of each fixed order are \(O(A^2)\), whereas \(B\) grows exponentially. The stated convergence of \(V/B^2\) follows by substitution. In particular on a small fixed neighborhood of \(s_*\),
\[
   V''(s/\sqrt L)/ (B^2 L)\ \longrightarrow\ V_\infty''(s),
   \qquad V_\infty''(s_*)=-33 E(s_*)^2<0.                           \tag{3}
\]
The convergence and bounds here are uniform in the compact normalized ray neighborhoods and compact positive \(X\)-interval of the limiting profile theorem. [Universal trace profile and turning point](https://github.com/the-omega-institute/trureturing-experiments/blob/9c05d08032cf9855df339fb4b371581db3c598da/experiments/quantum-geometry/radiation-four-standing-energy-asymptotic/README.md)

Choose a fixed small closed interval about \(s_*\) on which \(V_\infty''<0\). The limit of \(w(s/\sqrt L)/B\) is \(-Y(s)\), since \(r=O(A^2)\). The strict minimum of this limit at \(s_*\) implies that the corresponding finite-amplitude trace has an interior minimum at some \(\theta_A\) in the scaled interval. Every such minimum satisfies \(g(\theta_A)=0\), by the constant lower viscosity test and \(g\ge0\). At any contact \(g(\theta)=0\), the derivative magnitude in (1) tends to zero nearby by continuity of \(g\). Integrating the almost-everywhere slope proves \(w'(\theta)=0\) there. Differentiating the nonnegative \(g\) at this contact then gives
\[
                        2yr'-V'=0.                               \tag{4}
\]
The Lipschitz bound \(|y'|=O(B\sqrt L)\) on the scaled compact interval follows from the exact equation and \(R(z)\ge12\sqrt z\), as in the limiting profile theorem. Therefore the absolutely continuous function \(A_0(\theta)=2yr'-V'\) has derivative
\[
 A_0'=2y'r'+2yr''-V''\ \ge c B^2 L>0
                                                               \tag{5}
\]
almost everywhere in the chosen interval for all sufficiently large \(A\). For this bound \(y=O(B)\), \(|r'|+|r''|=O(A^2)\), and (3) makes the last term dominate. This proves uniqueness of the zero of \(A_0\) there and hence uniqueness of the contact. Local uniform profile convergence and strictness of the limiting minimum give \(\sqrt L\theta_A\to s_*\). The contact satisfies \(y_A:=y(\theta_A)>0\) and \(y_A/B\to Y(s_*)\).

On both sides of this unique contact in the chosen interval, \(g>0\) and the continuous derivative magnitude in (1) is strictly positive. A local minimum at such a point would violate the lower viscosity test. Within each component on that interval the trace increases up to at most one maximum and decreases thereafter, by this prohibition on local minima. Strictness of the minimum at the contact therefore gives the decreasing branch immediately to its left and increasing branch immediately to its right. Their derivative signs hold on open intervals up to the contact. Each branch is classical by the signed first-order equation, whose right-hand side is smooth wherever \(g>0\). The contact itself is the only possible join in a smaller two-sided neighborhood.

## Matching derivatives at the contact

Fix any sufficiently large finite \(A\) and let \(d=|\theta-\theta_A|\). Define
\[
 H_c=2(r'(\theta_A))^2+2y_A r''(\theta_A)-V''(\theta_A)>0,\qquad
 Q_c=\frac{\sqrt6}{S(\theta_A)} .
\]
The positivity follows from (5) and \(y'=r'\) at the contact. The function \(A_0\) is differentiable at it with derivative \(H_c\). On either of the two adjacent monotone branches, \(w'=\operatorname{sign}(\theta-\theta_A)Q(\theta,g)\sqrt g\). Thus the outward derivative of \(g\) satisfies
\[
 \frac{dg}{dd}
       = H_c d+o(d)-2yQ(\theta,g)\sqrt g.                           \tag{6}
\]
There is a local quadratic upper bound \(g=O(d^2)\). In fact the Lipschitz bound on \(A_0\), the zero in (4), and \(|w'|\le C\sqrt g\) give \(|dg/dd|\le C(d+\sqrt g)\). Integrating on \([0,d]\) and bounding by the maximum of \(g\) yields the quadratic upper bound.

Set \(J(d)=g/d^2\), which is nonnegative and bounded. In logarithmic distance \(\lambda=\log d\), equation (6) becomes
\[
 \frac{dJ}{d\lambda}=H_c-2y_AQ_c\sqrt J-2J+o(1).
\]
The error tends to zero as \(\lambda\to-\infty\), since \(J\) is bounded and \(yQ\to y_AQ_c\). The right-hand limiting function is strictly decreasing on \([0,\infty)\) and has a unique positive zero \(J_c\). For any margin \(\varepsilon>0\), throughout sufficiently negative \(\lambda\) its perturbed value is strictly negative above \(J_c+\varepsilon\) and strictly positive below \(J_c-\varepsilon\) whenever the latter set is nonempty. A trajectory in the upper region persists there going backward and grows without bound at least linearly in backward logarithmic time. A trajectory in the lower region persists there going backward and becomes negative in finite backward logarithmic time. Both violate the bounds on \(J\). Therefore \(J\to J_c\) on both sides.

Equation (6) now also gives \((dg/dd)/d\to H_c-2y_AQ_c\sqrt{J_c}=2J_c\). Differentiate the factored derivative in (1) on either open branch. The derivative of \(\sqrt g\) in the outward variable tends to \(\sqrt{J_c}\), and the derivative of \(Q\) stays bounded there. Both one-sided derivatives of \(w'\) consequently match the positive derivative at the contact,
\[
       \mu_A=w''(\theta_A)=Q_c\sqrt{J_c}>0,\qquad
       \frac{S(\theta_A)^2}{3}\mu_A^2+2y_A\mu_A=H_c.               \tag{7}
\]
This proves that \(w'\) is \(C^1\) across the contact, with the matching first derivatives obtained from the equation on the two branches.

## The initial material compression

By the uniform scaling of (2)–(5), the coefficients of (7) obey
\[
 \frac{S(\theta_A)^2 L}{B^2}\to E(s_*)^2,\quad
 \frac{y_A}{B^2}\to0,\quad
 \frac{H_c}{B^2 L}\to33E(s_*)^2.
\]
Divide (7) by \(B^2L\) and put \(d_A=\mu_A/L\). The resulting equation has leading quadratic coefficient \(E(s_*)^2/3>0\), linear coefficient \(2y_A/B^2\to0\), and right-hand side \(33E(s_*)^2\). Its unique positive root satisfies
\[
                          \mu_A/L\longrightarrow3\sqrt{11}.        \tag{8}
\]

Let \(a_{\rm ref}>0\) denote the initial spatial metric scale, \(H>0\) the reference expansion rate, and \(\theta=N_{\rm wave}x\) the dimensionless angle in terms of the unscaled conformal longitudinal coordinate. Then \(X=N_{\rm wave}^2/(a_{\rm ref}H)^2\). The initial conformal lapse is \(\Omega=a_{\rm ref} e^u\). The signed physical velocity is \(v=-S w'/(6\ell)\), where \(\ell=1+O((w')^2)\) near the contact. It is \(C^1\) there by (7), and
\[
           v(0,x_A)=0,\qquad v_x(0,x_A)=-\Omega H\,S^2\mu_A/6,
                    \qquad x_A=\theta_A/N_{\rm wave}.
\]
This uses \(N_{\rm wave}=\Omega H S\). The initial metric has homogeneous volume \(V_0=a_{\rm ref}^3\) and the initial proper particle density satisfies \(n=(D_0/V_0)\sqrt{1-v^2}\) from the fixed material density \(D_0\). The conformal metric data give \(G_\tau=\Omega Hy\) for \(G=\alpha+2\beta\), independently of the trace-free momentum \(p\). These are the signed velocity and metric normalizations in the marked conformal development. [Conformal initial data](https://github.com/the-omega-institute/trureturing-experiments/blob/ed47be01883cd577a6efa45a071cc2b530aff907/experiments/quantum-geometry/radiation-planar-areal-development/README.md)

Use the marked Einstein–Euler development with current \(D=e^G n\gamma\), \(\gamma=(1-v^2)^{-1/2}\). In a neighborhood of \(x_A\) its initial acoustic and first metric data are \(C^1\). Local weak–strong agreement from the periodic contact obstruction applies. It uses the strictly convex acoustic entropy of the marked development and the quadratic energy of the metric characteristic variables, followed by linear continuity in the classical velocity. It gives continuous \(n\) there, with its classical material-path derivative. [Marked conformal development](https://github.com/the-omega-institute/trureturing-experiments/blob/ccf55f39c340d243c8e70eab6ec5a6aab7d620ff/experiments/quantum-geometry/radiation-planar-marked-development/README.md) · [Local weak–strong agreement and periodic volume obstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/293685e0dfa3488e1347c95080b8e88848e8ba8a/experiments/quantum-geometry/radiation-periodic-volume-growth/README.md)

At the initial contact, \(v=0\) and the \(\log\gamma\) derivative vanishes. Along the contact material path, the continuity equation gives the initial rate \((\log n)_\tau=-G_\tau-v_x\). Thus
\[
 \frac{(\log n)_\tau(0,x_A)}{\Omega(0,x_A) H B^2}
     =\frac{S(\theta_A)^2\mu_A}{6B^2}-\frac{y_A}{B^2}
                    \longrightarrow\frac{\sqrt{11}}2 e^{-11/7}>0. \tag{9}
\]
The convergence is uniform in the normalized ray and \(X\)-parameter sets of the trace asymptotic, and in particular covers both orientations of both critical lines. The coefficient in (9) is the initial rate in the unscaled conformal clock, divided by the displayed local factors. The positivity at each sufficiently large finite amplitude implies an open region of increasing proper particle density on the material path from \(x_A\) for sufficiently short positive time. The duration of this conclusion may depend on the amplitude and the input.

## Periodic slices

Use the winding-one material coordinate \(Z\), with \(Z(0,x)=x\), \(Z_x=D/D_0\) and \(Z_\tau=-vD/D_0\). The material path from \(x_A\) has fixed label \(Z_A=x_A\). Its proper particle density is initially \(D_0/V_0\) and is strictly larger for all sufficiently small positive times. In the classical neighborhood of this path, the cap on the induced volume density of a graph \(\tau=f(Z)\) is \(D_0/n\). Indeed its metric density squared is
\[
 e^{2G}\big(m^2+2mv f'-(1-v^2)(f')^2\big)\le(D_0/n)^2,\qquad
 m=D_0/(e^G n\gamma).
\]
Any short positive spacelike Lipschitz material graph on the whole circle includes \(Z_A\). By continuity of \(n\) in this contact neighborhood, constant volume \(V_{\rm graph}\) almost everywhere on the graph implies \(V_{\rm graph}\le D_0/n(f(Z_A),Z_A)<V_0\). This is the same cap argument as for the single-mode periodic contact. It establishes the nondecreasing-volume obstruction for the four-standing rays even when the leaves have corners close to the separating rarefaction.

## Replay

The standard-library script checks the pinned trace and development sources. It verifies the curvature constant, the constitutive coefficient at the contact, the rescaled positive-root equation, and a rational enclosure of the strictly positive rate in (9). It also replays the earlier universal profile and periodic volume-cap checks. The finite-amplitude contact and development arguments are established by the written proof above.

~~~sh
python3 -B ch39-radiation-four-standing-volume-growth.py
~~~
