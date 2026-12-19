# Quantum uncertainty at the reverse critical saddle

The first threshold of the two-standing radiation polynomial permits a possible reverse-time dissipation atom, represented by the positive operator \(Q_c\). The complementary record space is zero if \(\|Q_c(r)\|\) stays strictly below one along any sequence of strict readings approaching the critical time. Here we analyze the longitudinal saddle on its critical scale. For a smooth modified nonlinear comparison agreeing with the leading critical force near its saddle, a bounded logarithmic observable and quantum uncertainty rule out uniform tightness in both rescaled longitudinal quadratures. We give a precise perturbation criterion for transferring this argument to the actual polynomial and identify the remaining localization problem.

## Entrance paths characterized by the record defect

Write \(c\) for the first critical reading and \(b>c\) for a strict terminal reading. Let \({\cal K}_b\) be the orthogonal complement of the critical forward physical record isometry in \(\mathcal H\oplus{\cal R}_o(c,b)\), as in the critical record completion result. Fix a nonzero normalized \(k_b=(u(b),h_b)\in{\cal K}_b\). Strict record unitarity and its concatenation carry this element back to \(k_r=(u(r),h_r)\in{\cal K}_r\) for every \(c<r<b\), with \(h_r=h_b|_{(c,r)}\). The transport between these complementary spaces has zero added incoming record. Consequently
\[
 u(v)=V(v,r)u(r),\qquad c<r<v\le b,
 \qquad
 \|u(r)\|^2=1-\|h_b|_{(c,r)}\|^2 .
 \tag{1}
\]
The strict incoming trace vanishes, and \(h_b|_{(r,b)}\) is the usual normalized outgoing trace of this forward homogeneous trajectory. Its norm tends to one as \(r\downarrow c\). Its weak limit at the critical reading is zero: orthogonality gives \(V(r,c)^*u(r)+O_{r,c}^*h_r=0\), and for any fixed \(\phi\in\mathcal H\), the strong diagonal continuity \(V(r,c)\phi\to\phi\) and \(\|h_r\|\to0\) give \(\langle\phi,u(r)\rangle\to0\).

There is also a converse. Suppose that for \(c<r\le b\) a finite-norm trajectory obeys the homogeneous restart in (1), has a bounded nonzero limiting norm as \(r\downarrow c\), and converges weakly to zero there. Its outgoing records on \((r,b)\) are consistent and have a finite total norm by the strict energy identity, so glue to \(h_b\). Then \((u(b),h_b)\in{\cal K}_b\). To verify this orthogonality, take a fixed critical initial vector and a smooth incoming record supported away from \(c\), whose combined choices are dense. For \(r\) earlier than that support use strict driven reciprocity and concatenation to move the endpoint pairing back to the pairing of \((u(r),h_b|_{(c,r)})\) with \((V(r,c)\phi,O_{r,c}\phi)\). Both terms tend to zero by the weak-zero property, the strong diagonal continuity, and the shrinking record norm. The pairing is independent of \(r\). This proves the equivalence between a nonzero complementary space and a bounded forward homogeneous trajectory on the strict interval which enters from weak zero at the critical reading.

This equivalence sharpens the localization question. Such a trajectory is a fixed Hilbert vector at each strict reading propagated forward by the actual polynomial, with vanishing incoming trace and arbitrarily small outgoing record near \(c\). It has no strong initial value at \(c\). These facts do not by themselves control its rescaled phase-space distributions.

## A lower occupation scale for every entrance path

The weak-zero entrance property imposes an unconditional lower occupation scale, without graph-domain assumptions at the critical time. Let \(W=1+N_1+N_2\) in the fixed physical Hermite basis. For every real \(m\ge1\), an entrance path normalized as in (1) satisfies
\[
 F_m(v):=\langle u(v),W^{-m}u(v)\rangle
         \le (C_m(v-c)/m)^m,\qquad c<v\le b ,
 \tag{1a}
\]
where \(C_m\) is a finite constant on the chosen compact interval of the actual smooth polynomial coefficients.

For a proof write the Hermite indices as \(\alpha=(n_1,n_2)\), with weight \(w_\alpha=1+n_1+n_2\). Each quartic or lower polynomial has a fixed finite band of possible index increments, with at most a fixed number of entries in each row and column. Its entries satisfy \(|A_{\alpha\beta}(v)|\le C w_\alpha^2\), and on that band \(w_\alpha,w_\beta\) are uniformly comparable and \(|w_\alpha-w_\beta|\) is bounded. Take a smooth cutoff \(\chi\) equal to one on \([0,1]\), zero on \([2,\infty)\), and let \(M_{m,N}=\chi(W/N)W^{-m}\). The finite-dimensional diagonal expectation has an ordinary differentiable product rule along the weak finite-test equation. Its derivative is the finite-test commutator \(i[A,M_{m,N}]\). On the finite band,
\[
 |(\chi(w_\alpha/N)w_\alpha^{-m}
        -\chi(w_\beta/N)w_\beta^{-m})|
                      \le C_m w_\alpha^{-m-1}.
\]
This follows by the mean value estimate and the factor \(N^{-1}\) on the cutoff's transition, where the weights are comparable to \(N\). The entries of the normalized commutator
\[
 W^{(m-1)/2} i[A,M_{m,N}]W^{(m-1)/2}
\]
are consequently uniformly bounded. Its row and column sums are bounded because of the finite band. Schur's inequality gives a uniform bounded-operator norm and the pointwise entry convergence on the band gives strong convergence as \(N\to\infty\), first on finite Hermite vectors and then by density. These facts give the exact expectation derivative for \(W^{-m}\) by integrating the finite-test identity on compact strict subintervals, using \(W^{(1-m)/2}u\) as the bounded weighted vector in the commutator pairing and dominated convergence. The cutoff expectations themselves converge by the norm convergence of their bounded diagonal observables. Thus \(F_m\) is locally absolutely continuous and
\[
 F_m'(v)\le C_m\langle u(v),W^{1-m}u(v)\rangle
             \le C_m F_m(v)^{\,1-1/m}.
\]
The last inequality is Hölder interpolation of the positive occupation weights with total norm at most one. For \(m=1\) its rightmost factor is taken as one. The operator \(W^{-m/2}\) is compact and \(u(v)\rightharpoonup0\) as \(v\downarrow c\), so \(F_m(c+)=0\). Integrating the differential inequality for \((F_m+\varepsilon)^{1/m}\) and then sending \(\varepsilon\downarrow0\) proves (1a).

In particular for any \(R>0\),
\[
 \limsup_{v\downarrow c}
   \|\mathbf1_{\{(v-c)W\le R\}}u(v)\|^2
                \le (C_m R/m)^m . \tag{1b}
\]
This is Markov's inequality applied to the inverse occupation weight on the displayed spectral range. It forces a putative entrance state to occupy weights at least of order \((v-c)^{-1}\) in probability. The saddle scale studied below would have weights of order \((v-c)^{-3/2}\), so (1b) by itself supplies a lower-scale exclusion and does not give tightness at that saddle scale.

## Longitudinal critical scaling

In reversed time write the distance to the threshold as \(h=c_{\rm rev}-\tau>0\), and set \(\sigma=-\log h\). The smooth stationary longitudinal shear near the critical double direction has leading reversed quartic
\[
 -\kappa h x^4+a x^2\eta^2+x^2B(U)+\text{higher normal monomials},
 \qquad a>0,\ \kappa>0,\ B>0 .
\]
The pure stationary value is \(-\kappa h+O(h^2)\). Here \(U\) is the transverse canonical pair and \(B\) positive definite in reverse time. In the longitudinal leading comparison, temporarily omit the transverse variables and higher terms. On either end put \(r=\log|x|\) with the unitary half-density \(|x|^{-1/2}\). The symmetric dilation \(x\eta\) becomes \(D_r=-i\partial_r\), and the exact Weyl \(x^2\eta^2\) differs from its square only by a fixed constant. That constant in the rescaled generator is of order \(h^2\) and a scalar phase. Set \(q=r-\frac34\sigma-q_*\), and let \(\pi=h D_q\). The recentered leading longitudinal equation in logarithmic time, after removal of a scalar, is
\[
 ih\partial_\sigma\psi
    =\left(a\pi^2-\kappa e^{4(q+q_*)}-\tfrac34\pi\right)\psi,
 \qquad h=e^{-\sigma}.
\]
Choose \(e^{4q_*}=3/(32a\kappa)\). Write \(\mathcal D=\partial_\sigma+(i/h)[P,\cdot]\) for the Heisenberg derivative of an observable, including the explicit time dependence of \(\pi\). For \(v=2a\pi-\frac34\), these operators obey the exact identities
\[
 \mathcal D q=v,\qquad \mathcal D v=-v+F(q),\qquad
 F(q)=\frac34(e^{4q}-1) .
 \tag{2}
\]
The same equations govern the limiting classical scaled saddle. At \(q=v=0\) the eigenvalues are \(\lambda_\pm=(-1\pm\sqrt{13})/2\). Critical-arrival rays form a saddle stable set. The shrinking quantum parameter is the same \(h\) as the distance in time. We seek to exclude all-time tightness of a fixed finite-norm path in these rescaled variables.

## A smooth global nonlinear comparison

For a small constant \(\epsilon_0>0\) choose a smooth monotone force \(\widetilde F\) on the entire real line, agreeing with \(F\) near zero, satisfying \(3-\epsilon_0\le\widetilde F'\le3+\epsilon_0\), and linear outside a bounded interval. For instance, choose an even cutoff equal to one on a sufficiently small interval about zero and supported where \(|3e^{4q}-3|<\epsilon_0\). Multiply \(3e^{4q}-3\) by that cutoff, add 3, and integrate from zero. We study the real comparison Schrödinger generator
\[
 P=a(hD_q)^2-\tfrac34 hD_q+\widetilde V(q),\qquad
 \widetilde V'=-(\widetilde F+3/4)/(2a).
\]
It then obeys (2) with \(\widetilde F\) in place of \(F\). Its real potential grows at most quadratically and has bounded derivatives of order two and above. On any finite logarithmic time interval \(h\) is bounded above and below by positive constants, and this real second-order generator has an ordinary unitary propagator preserving Schwartz functions. This can be obtained by finite Hermite approximation and oscillator moments. Specifically use the comparison oscillator \(W_0=1+q^2+D_q^2\). The commutators of the generator with its integer powers give forms bounded by a constant times the corresponding oscillator moment, by expanding the finite powers and differentiating the smooth potential. Its first derivative has at most linear growth and higher derivatives are bounded. Finite Hermite projections commute with \(W_0\); the moment inequalities on finite logarithmic intervals thus pass to limits. Vanishing high-occupation tails and equicontinuous finite-test coordinates give the strong limit for Schwartz data, preserving each moment. Its graph equation and symmetry give uniqueness and preservation of norm. Reversing the finite interval gives the inverse evolution, and density extends it to all Hilbert data. This also supplies the domain approximation used in the logarithmic-observable calculation below.

Consider the stable and unstable invariant graph functions \(v=s_-(q), v=s_+(q)\) of (2) with the modified force. The local smooth graphs exist by the hyperbolic stable and unstable manifold theorem, and have slopes \(\lambda_\pm\) at zero. They solve
\[
 s_\pm' s_\pm=-s_\pm+\widetilde F .
\]
Both extend globally as smooth graphs, with slopes uniformly close to the respective \(\lambda_\pm\) if \(\epsilon_0\) is small. For a proof put \(m=3-\epsilon_0,M=3+\epsilon_0\). On \(q>0\) the stable graph \(w=-s_-\) satisfies \(w'=1+\widetilde F/w\), and the unstable graph \(u=s_+\) satisfies \(u'=-1+\widetilde F/u\). Let
\[
 \beta_k=(1+\sqrt{1+4k})/2,\qquad
 \gamma_k=(-1+\sqrt{1+4k})/2 .
\]
Elementary differential comparison using \(mq\le\widetilde F(q)\le Mq\) traps \(w\) between \(\beta_m q,\beta_M q\) and \(u\) between \(\gamma_m q,\gamma_M q\): at contact with either affine bound its derivative has the inward sign. These local inequalities extend by continuation and keep the right sides smooth away from zero. The reflected negative half-line obeys the same comparison with force \(-\widetilde F(-q)\). In particular
\[
 \begin{split}
 a_X(q)&=-1-s_-'(q)\in[m/\beta_M,M/\beta_m],\\
 a_Y(q)&=-1-s_+'(q)\in[-M/\gamma_m,-m/\gamma_M].
 \end{split}
 \tag{3}
\]
These intervals shrink to \(\lambda_+,\lambda_-\) as \(\epsilon_0\to0\). The second and higher graph derivatives are bounded. For example differentiating \(s'=-1+\widetilde F/s\) at large \(|q|\), with \(|s|\gtrsim|q|\), gives \(s''=O(|q|^{-1})\), and further differentiation gives bounded higher derivatives. Near zero this follows from smooth hyperbolic manifold graphs. Also \(s_+'-s_-'\) has a positive lower bound.

## Exact quantum graph and logarithmic derivatives

Define the self-adjoint first-order observables
\[
 X=2ahD_q-\tfrac34-s_-(q),\qquad
 Y=2ahD_q-\tfrac34-s_+(q).
\]
Each is unitarily equivalent to \(2ahD_q\) by multiplication by a quadratic-growth smooth gauge phase. All calculations initially use the Schwartz core at finite logarithmic time. The kinetic generator is quadratic in \(\pi\), so for a smooth position function \(s\), \(\mathcal D s(q)=\frac12(s'v+vs')\) exactly. Applying the invariant graph equation gives
\[
 \mathcal D X=\tfrac12(a_X X+X a_X),\qquad
 \mathcal D Y=\tfrac12(a_Y Y+Y a_Y).
 \tag{4}
\]
For a real multiplication function \(a_X\), the derivative of \(X^2\) is
\[
 \mathcal D X^2=2 X a_X X+\tfrac12[X,[X,a_X]] .
\]
The double commutator is \(-(2ah)^2a_X''\), hence bounded by \(Ch^2\). If \(a_-\le a_X\le a_+\) and \(b_-\le a_Y\le b_+\) are the bounds from (3), this gives
\[
 2a_- X^2-Ch^2\le\mathcal D X^2\le2a_+ X^2+Ch^2,\qquad
 2b_- Y^2-Ch^2\le\mathcal D Y^2\le2b_+ Y^2+Ch^2 .
 \tag{5}
\]

For fixed small \(\alpha>0\) and \(R>0\), take \(h\) sufficiently small that \(\alpha h<R^2\). Define a bounded nonnegative function of a self-adjoint operator \(Z\) by
\[
 \mathcal F_R(Z)=
 \log\frac{Z^2+\alpha h}{Z^2+R^2}-\log\frac{\alpha h}{R^2}
 =\int_{\alpha h}^{R^2}
             \big(s^{-1}-(Z^2+s)^{-1}\big)\,ds .
\]
It is between zero and \(\log(R^2/(\alpha h))=\sigma+\log(R^2/\alpha)\). The difference \(G_R=\mathcal F_R(X)-\mathcal F_R(Y)\) has upper bound \(\sigma+\log(R^2/\alpha)\). Using this bounded resolvent representation avoids separately differentiating an unbounded logarithm. If \(R_s=(Z^2+s)^{-1}\), the Heisenberg derivative obeys \(\mathcal D R_s=-R_s(\mathcal D Z^2)R_s\) for fixed \(s\). On every finite logarithmic interval these resolvents and their derivatives act on Schwartz states: after the smooth gauge they are scalar momentum resolvents with polynomially bounded derivatives. Gauge phase and its inverse preserve the Schwartz space under the graph derivative bounds above. Thus the identity follows by differentiating the inverse equation on the common core. The finite integral in \(s\), including the derivative of its lower endpoint \(\alpha h\), is legitimate in the quadratic pairing of a Schwartz trajectory. The resulting integrated inequalities for bounded observables extend by unitary density to each Hilbert input, with constants independent of that input.

Using (5) in the resolvent integral gives, as a form inequality for the derivative along such solutions,
\[
 \begin{split}
 \mathcal D \mathcal F_R(X)&\ge
 (2a_-+1)\frac{X^2}{X^2+\alpha h}
        -2a_+\frac{X^2}{X^2+R^2}-C_\alpha h,\\
 \mathcal D \mathcal F_R(Y)&\le
 (2b_++1)\frac{Y^2}{Y^2+\alpha h}
        -2b_-\frac{Y^2}{Y^2+R^2}+C_\alpha h .
 \end{split} \tag{6}
\]
To see the first formula explicitly, differentiate the two logarithm resolvents. The lower bound for the logarithm with cutoff \(\alpha h\) is \(2a_-X^2/(X^2+\alpha h)-\alpha h/(X^2+\alpha h)-Ch^2/(X^2+\alpha h)\), and the upper bound for the logarithm with \(R^2\) is \(2a_+X^2/(X^2+R^2)+Ch^2/(X^2+R^2)\). The derivative of the final scalar logarithm contributes \(+1\). This yields (6), and reversing the inequalities for \(Y\) gives its second line. Equivalently these computations follow directly from the finite resolvent representation by elementary scalar integration. There is no longitudinal differential truncation error in (4)–(6).

## Uniform uncertainty and a subunit tightness bound

We now bound both small-coordinate fractions in (6) from below using quantum uncertainty. For \(L>1\) let \(E_X,E_Y\) be the spectral projections of \(X,Y\) on the interval \([-L\sqrt{\alpha h}, L\sqrt{\alpha h}]\). Each of these self-adjoint operators is a scalar gauge transform of \(2ahD_q\). The kernel of the unitary map between their momentum representations is the Fourier integral of a multiplication phase whose second derivative is \((s_+'-s_-')/(2a)\) times \(h^{-1}\) and is bounded away from zero in units of \(h^{-1}\). More explicitly the momentum-variable kernel is
\[
 \frac{1}{4\pi a h}\int_{\mathbb R}
       \exp\left(\frac{i}{2ah}
          (\Phi_Y(q)-\Phi_X(q)+(\zeta-\zeta')q)\right)dq,
 \qquad \Phi_Y'-\Phi_X'=s_+-s_- .
\]
Here \(\zeta,\zeta'\) are the two real momentum variables. The phase derivative is strictly monotone with second derivative bounded below independently of these variables. Its oscillatory integral has absolute bound \(C\sqrt h\), uniformly. For completeness split the integral where the unscaled phase derivative has magnitude below \(\sqrt h\) and its complement. The first set has length \(O(\sqrt h)\) by the lower slope bound. Integrating by parts on each remaining half-line gives \(O(\sqrt h)\), because the derivative is monotone, tends to infinity in magnitude at the respective ends, and the reciprocal derivative variation is bounded by its endpoint value. Thus the full kernel is bounded by \(C h^{-1/2}\). Its Hilbert–Schmidt norm on the two restricted momentum intervals bounds
\[
 \|E_X E_Y\|\le C L\sqrt\alpha .
 \tag{7}
\]
This estimate holds on \(L^2(\mathbb R)\) and after tensoring with any auxiliary Hilbert space. The elementary orthogonal projection bound \(\|E_X+E_Y\|\le1+\|E_XE_Y\|\) now gives for every normalized vector
\[
 \left\langle\frac{X^2}{X^2+\alpha h}
              +\frac{Y^2}{Y^2+\alpha h}\right\rangle
 \ge\frac{L^2}{1+L^2}(1-C L\sqrt\alpha).
 \tag{8}
\]
Choose \(L\) large and then \(\alpha\) sufficiently small to make the right side at least \(9/10\). These are fixed constants independent of \(h\).

By (3), after sufficiently small \(\epsilon_0\), the two positive coefficients \(2a_-+1,-2b_+-1\) in the lower bound for \(\mathcal D G_R\) are both as close as desired to \(\sqrt{13}\). They can in particular be chosen larger than \(3\). Equations (6)–(8) therefore yield constants \(\gamma>1,C\), independent of \(R\) and time, such that every normalized comparison trajectory satisfies
\[
 \partial_\sigma\langle G_R\rangle\ge
  \gamma-C\left\langle\frac{X^2}{X^2+R^2}
                       +\frac{Y^2}{Y^2+R^2}\right\rangle-C_\alpha h .
\]
Since \(G_R\le \sigma+\log(R^2/\alpha)\) and its initial expectation is finite for each fixed \(R\), integration gives
\[
 \boxed{\displaystyle
 \liminf_{\Sigma\to\infty}\frac1{\Sigma-\sigma_0}
  \int_{\sigma_0}^{\Sigma}\left\langle
     \frac{X^2}{X^2+R^2}+\frac{Y^2}{Y^2+R^2}
                       \right\rangle d\sigma
          \ge\frac{\gamma-1}{C}>0
       \quad\text{for every fixed }R .}
 \tag{9}
\]
In particular the spectral distributions of \(X,Y\) cannot both remain tight on the rescaled saddle for all late times, even in the time-averaged sense. For example if both spectral tails outside a single bounded interval carry at most an arbitrarily small mass eventually, take \(R\) large in (9) and use the bound on \(Z^2/(Z^2+R^2)\) there to obtain a contradiction. The bounded capped observable also controls paths with small far tails of arbitrarily high moments. This is a quantitative quantum obstruction for the specified smooth nonlinear comparison, whose force agrees locally with the leading critical saddle.

## Actual polynomial and the precise perturbation gap

The preceding comparison can be transferred if the actual rescaled residual of (4) can be controlled on the logarithm resolvent-filtered states and the required tightness is proved. Here is a sufficient quantitative derivative criterion. Suppose a normalized rescaled trajectory has Heisenberg defects \(E_X=\mathcal D X-\frac12(a_X X+X a_X)\), \(E_Y=\mathcal D Y-\frac12(a_Y Y+Y a_Y)\) and that, for the relevant finite resolvent windows,
\[
 \|E_Z(Z^2+s)^{-1}\psi\|
       \le C\sqrt h\,e(\sigma)\|(Z^2+s)^{-1}\psi\|,
 \qquad Z=X,Y,\quad \alpha h\le s\le R^2 ,
 \tag{10}
\]
where the time average of \(|e(\sigma)|\) tends to zero. A similar condition in integrated quadratic pairings suffices. The extra logarithm derivative is the integral of the pairing of \(\{Z,E_Z\}_+\) between the resolvent-filtered states. Since \(\|Z(Z^2+s)^{-1}\|\le(2\sqrt s)^{-1}\) and \(\|(Z^2+s)^{-1}\|\le s^{-1}\), its absolute contribution is bounded by \(C\sqrt h|e(\sigma)|\int_{\alpha h}^{R^2}s^{-3/2}ds\le C_\alpha |e(\sigma)|\). It therefore has zero asymptotic time average. The conclusion (9) persists under this condition. Applying it to a bounded entrance trajectory from (1) would also require the corresponding evolution expectation product rule and control of any microlocal cutoff derivative. Together with tightness of its rescaled longitudinal distributions, these are sufficient to exclude such a trajectory.

The scale of the missing estimates is seen by retaining all actual normal coordinates. In the stationary pure longitudinal shear near threshold, the reversed quartic is
\[
 -\kappa h\,x^4+O(h^2)x^4
     +a(h)x^2\eta^2+b(h)x\eta^3+c(h)\eta^4
     +x^2B_h(U)+x\eta C_h(U)+\eta^2D_h(U)+f_h(U),
\]
where \(B_h\) is positive definite and the last three mixed/transverse coefficients have the indicated degrees two, two and four in \(U\). The absence of \(x^3\eta\) follows from the stationary shear. The cubic has only bidegree two transverse and one longitudinal, with lower Weyl terms of degrees at most two. On the critical scale write \(x=h^{-3/4}e^{q+q_*}\), \(\eta\) of leading size \(h^{-1/4}e^{-q-q_*}\pi\), and \(V_\perp=h^{1/4}U\). This last scale has transverse quantum parameter \(\sqrt h\), implemented by a transverse position dilation with that momentum scale. The longitudinal parameter is \(h\). Multiplying the reversed physical generator by \(h^2\) and including the logarithmic translations gives the leading rescaled symbol
\[
 a(0)\pi^2-\kappa e^{4(q+q_*)}-\tfrac34\pi
       +e^{2(q+q_*)}B_0(V_\perp).
 \tag{11}
\]
On bounded sets in these rescaled variables the remaining pure longitudinal cubic-normal term \(x\eta^3\) and mixed \(x\eta C\) term have size \(h^{1/2}\). The transverse dilation connection also has size \(h^{1/2}\), as a quadratic in the scaled transverse pair. The pure quartic-normal \(\eta^4\), mixed \(\eta^2D\), and transverse quartic have size \(h\). The bare cubic \(xT(U)\) has size \(h^{3/4}\), its \(\eta S(U)\) term size \(h^{5/4}\), and an \(x^2\) lower or stationary-shear-connection term size \(h^{1/2}\). These assertions follow by substituting the displayed normal scalings into each monomial. Weyl reorderings in the logarithmic longitudinal chart lose at least one power of the longitudinal \(hD_q\) scale and give the corresponding smaller terms. Smooth coefficient changes from \(a(h),B_h,\kappa+O(h)\) have at least one factor of \(h\). These are symbol bounds on compact rescaled sets, including their finite derivatives, rather than a uniform operator estimate on the full Hilbert space.

There is a local relative transverse action identity in the actual scaled symbol. To see it, keep the transverse Hilbert coordinates physical, writing \(V_\perp=h^{1/4}U\) only in the symbols. Thus the explicit derivative in logarithmic time of each transverse scaled letter is \(-V_\perp/4\). No transverse coordinate dilation is performed in this representation. Let \(Q_h(q,\pi,V_\perp)\) be the entire quadratic-in-\(V_\perp\) part of the rescaled physical symbol, including the actual quadratic and cubic contributions. It has leading \(e^{2(q+q_*)}B_0(V_\perp)\). Put
\[
 {\cal I}_h=e^{-2(q+q_*)}Q_h .
\]
On each fixed compact rescaled phase-space set it is comparable to \(|V_\perp|^2\) at small \(h\), and its longitudinal derivatives and coefficient derivatives, apart from the explicit scale derivative of the transverse letters, are \(O(\sqrt h)|V_\perp|^2\) including finitely many derivatives in the rescaled variables. This follows from the monomial bounds and the \(\pi,q\) independence of its leading \(B_0\). The fast transverse Poisson bracket of \(Q_h\) with \({\cal I}_h\) vanishes exactly, because they differ by a longitudinal scalar. The longitudinal bracket has relative size \(O(\sqrt h){\cal I}_h\) on compact sets. The remaining transverse quartic has size \(h\), so its bracket after the \(h^{-1/2}\) transverse time normalization costs \(O(\sqrt h)|V_\perp|^4\), bounded by \(O(\sqrt h){\cal I}_h\) there.

The exact mixed Weyl commutator has longitudinal parameter \(h\) and transverse parameter \(\sqrt h\). In the Heisenberg derivative divided by \(h\), a third contraction with one longitudinal and two transverse derivative pairs is \(O(h)\), and all terms with more longitudinal pairs are smaller. The term with three transverse pairs is exactly zero because \({\cal I}_h\) is transverse quadratic. These symbol bounds hold after compact rescaled cutoffs, with uniform derivatives, by the ordinary anisotropic product expansion. The explicit scale derivative of the quadratic transverse action contributes \(-{\cal I}_h/2\). Consequently within the compact rescaled chart the relative symbol identity is
\[
 {\cal D}{\cal I}_h=-\tfrac12{\cal I}_h+
                 O(\sqrt h\,{\cal I}_h)+O(h).
\]
The \(O(h)\) is a uniform local symbol remainder. In a microlocal propagation argument that controls cutoff errors and the form product rule, the leading real relative inequality becomes a form inequality with the same \(O(h)\) error: use the semiclassical positivity estimate in the mixed parameters, whose largest parameter is \(\sqrt h\), on the relative \(O(\sqrt h\,{\cal I}_h)\) correction. If such a localized normalized trajectory satisfies the resulting differential inequality, Gronwall yields \(\langle{\cal I}_h\rangle=O(\sqrt h)\) since \(h=e^{-\sigma}\), giving a bounded physical transverse second moment. This is a locally computed actual symbol mechanism, with the required trajectory localization and graph estimates left as explicit hypotheses rather than inferred from the critical record identity. The computation excludes a presumed \(O(1)\) relative growth from the fast mixed transverse term, but does not supply the higher transverse tail and resolvent bounds needed for (10).

The leading transverse term in (11) gives a longitudinal force involving \(B_0(V_\perp)\), so the uncoupled graph (4) cannot be applied directly. Even if the physical transverse number were bounded and \(V_\perp\) had typical size \(h^{1/4}\), its force and the actual longitudinal \(h^{1/2}\) lower terms would be of order \(\sqrt h\), which is the borderline size for (10), and need first-subleading compensation. In a finite transverse channel scalar reduction such a compensation can be constructed formally at the symbol level. If \(P_0+\sqrt h P_1+O(h)\) has smooth one-channel coefficients and induced derivative defect \(\sqrt h\,R_X(q,v)\), replace \(X\) by \(X+\sqrt h\,f_X(q)\). On the stable graph solve
\[
 s_-(q) f_X'(q)-(a_X(q)+1/2)f_X(q)
                     =-R_X(q,s_-(q)).
\]
Since the stable \(q\) flow converges to zero in forward logarithmic time and \(a_X+1/2>0\), the unique bounded local solution is obtained from the forward exponentially weighted integral of its right-hand source with the sign reversed. Its smoothness follows by differentiating the convergent integral along the stable flow. For \(Y\) solve the analogous equation on the unstable curve using its backward attracting flow and \(a_Y+1/2<0\). The corrected first-subleading residual then vanishes on each respective invariant curve and factors by the defining \(X\) or \(Y\) variable. This suggests a route to a remainder \(O(h)\) after absorbing the smooth multiplicative coefficient correction. It does not establish the needed transverse reduction or a resolvent-localized norm bound for the actual polynomial.

The entrance characterization (1) gives no uniform microlocal tightness for \(q,\pi,V_\perp\) at the shrinking critical scale. The previous strict moment constants depend on the separating simple roots, and the weak-zero limit only implies loss of mass on fixed phase-space compact sets. Thus a proof of tightness on the scale of (11), and of the compensated transverse and longitudinal derivative estimate (10), or another critical positive-current bound, is still required to eliminate \(Q_c\). Formula (9) is an exact saddle escape criterion for the modified nonlinear longitudinal generator, with the missing bridge to the full coupled model specified at the operator scale.

## Replay

The companion script uses the pinned actual two-standing and critical physical-symbol coefficient producers to evaluate the pure critical Hessian and opening rate at the unit clock scale. It gives \(t_c\approx0.16569663298515\), \(a\approx0.013238809743173\), \(\kappa\approx0.035726870149769\), and \(q_*\approx1.32233280624550\). For a smooth modified force satisfying \(2.99\le\widetilde F'\le3.01\), it numerically integrates the stable and unstable graph equations on each half-line, verifying the comparison slope bounds at 120 log-spaced samples on each branch. Using the conservative oscillatory-kernel constant from the integration-by-parts argument, its parameters \(L=10,\alpha=10^{-8}\) give a projection-overlap upper bound about \(0.00620\), a lower bound \(0.98396\) in (8), and a mean escape bound about \(0.54484\) in (9) for the sum of the two large-coordinate ratios. These constants are obtained from the analytic inequalities, while the graph integration is a finite numerical diagnostic.

The script also checks the displayed actual monomial powers in the two semiclassical parameters by exact rational exponents, including the mixed third-contraction error estimates for the quadratic transverse action. This verifies the coefficient-scale mechanism. The tightness of the real entrance trajectory in its rescaled phase-space coordinates remains a separate question.

Run with Python and mpmath, NumPy and SciPy. Supply --two and --critical in a separate scratch layout for the two pinned source paths.
