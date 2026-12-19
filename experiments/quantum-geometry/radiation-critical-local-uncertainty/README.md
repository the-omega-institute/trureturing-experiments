# Local quantum uncertainty at the actual critical-arrival curve

The actual two-standing radiation evolution has a possible complementary critical record space. Its nonzero directions would produce normalized homogeneous entrance trajectories with zero weak initial value at criticality. The previous ray classification confines every compact longitudinal semiclassical measure in finitely many transverse oscillator channels to the critical-arrival stable curves. We now use that quantitative microlocal exclusion, a first-subleading correction of the saddle observables and a positive local cutoff current to prove a necessary constraint on every such actual entrance trajectory. Its integrated finite-channel mass in a fixed small saddle neighborhood decays as criticality is approached. Combining this estimate with exact overlap transport gives pointwise vanishing for every compact longitudinal phase-space cutoff and every fixed finite transverse window. Quantitatively, the squared detected norm is \(O((1+|\log h|)h^{1/4})\), where \(h\) is the distance from the critical reading. Thus every compact fixed-channel critical-scale semiclassical measure of a possible actual entrance is zero.

[Actual coupled positive-drift polynomial](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553) · [Actual compact regular-flow and finite-band estimates](https://github.com/the-omega-institute/trureturing-experiments/issues/2571)

## The actual logarithmic chart and its local normal coefficients

Use the analytic increasing drift time, with first critical value \(c\), and the fixed canonical shear placing the repeated pure second-mode characteristic at longitudinal slope zero. Let \(u(c+h)\) be a bulk entrance trajectory associated to a unit complementary record direction. It obeys the homogeneous forward equation on every strict interval \(h>0\), and \(\|u(c+h)\|\to1\) as \(h\downarrow0\). The homogeneous equation holds weakly on finite Hermite tests.

Put \(\sigma=-\log h\), choose one longitudinal end \(x>0\), and set
\[
 x=h^{-3/4}e^{q+q_*},\qquad
 e^{4q_*}=\frac{3}{32a\kappa},\qquad
 \pi=hD_q,\qquad D_q=-i\partial_q .
\]
Here \(\kappa>0\) is the time derivative of the pure quartic on the double direction, and \(-2a<0\) is its second slope derivative. The chart on \(x<0\) uses \(|x|\) and its canonical reflected momentum. The unitary half-density on each end is \(w_\sigma(q)=|x|^{1/2}u(c+h,x)\), with the actual transverse Hilbert coordinate retained. In both charts the reversed leading symbol in the equation \(ih\partial_\sigma w_\sigma=P_h^{\rm log}w_\sigma\) is the scalar
\[
 p_0(q,\pi)=a\pi^2-\tfrac34\pi-\kappa e^{4(q+q_*)}.
 \tag{1}
\]
The term \(-3\pi/4\) is the connection of the moving logarithmic coordinate. For example \(d\log|x|/d\sigma=3/4\) at fixed \(q\), so its contribution to the differential equation is \(i h(3/4)\partial_q=-3\pi/4\). The Heisenberg derivative of \(\pi=hD_q\) includes its explicit derivative \(-\pi\). Writing \(v=2a\pi-3/4\), the leading real equations are
\[
 {\cal D}q=v,\qquad {\cal D}v=-v+F(q),\qquad
 F(q)=\tfrac34(e^{4q}-1). \tag{2}
\]

On each compact set in the \((q,\pi)\) chart the full actual shifted-to-real polynomial, in the fixed transverse oscillator basis, has expansion
\[
 P_h^{\rm log}=p_0\,1+\sqrt h D_1+hD_2+h^{5/4}D_{5/4}+\mathcal E_h .
 \tag{3}
\]
Here \(D_1\) is diagonal, with its eigenvalue differences equal to
\(e^{2(q+q_*)}(b_m-b_n)\), where \(b_m\) are the eigenvalues of the definite reversed mixed oscillator. Its nonzero gap magnitude is constant in the level difference apart from the displayed positive longitudinal factor. The matrices \(D_2,D_{5/4}\) have finite transverse band. On every fixed range of transverse levels, \(\mathcal E_h=O(h^{3/2})\) in all fixed-order differentiated symbol bounds. These are the actual critical monomial orders. The additional transformation from the \((X,P)\) chart, \(X=\pm e^{q+q_*},\ \pi=XP\), is an \(h\)-independent point transformation with its unitary half-density. A direct finite differential product expansion of each longitudinal monomial gives its substituted principal symbol and corrections with further nonnegative powers of \(h\). For the leading \(x^2\eta^2\) term this also follows by writing its Weyl operator as the square of the Weyl dilation operator plus a scalar correction of order \(h^2\). The connection in (1) is exact. Thus the first subleading coefficient remains the actual diagonal \(\sqrt h\) coefficient, and any lower order corrections enter (3) at order \(h\) or higher. The derivative in \(\sigma\) of each semiclassical compact symbol quantization includes \(-\pi\partial_\pi\) on its symbol, since \(\pi=hD_q\).

Choose a sufficiently small fixed neighborhood of \(q=0\) in which \(2.99< F'<3.01\). On all of \(\mathbb R\) replace \(F\) smoothly by \(\widetilde F\), agreeing on a smaller neighborhood, with \(2.99\le\widetilde F'\le3.01\) and linear outside a bounded interval. This scalar extension is used in constructing bounded test observables. Let \(s_-(q),s_+(q)\) be its stable and unstable invariant graph functions for \(v\), satisfying
\[
 s_\pm's_\pm=-s_\pm+\widetilde F,\qquad s_\pm(0)=0.
\]
They coincide locally with the corresponding graphs of (2). In fact the complete critical-arrival stable curve has the same graph on the whole small \(q\) interval where the forces agree. By the preceding global classification, every point of that stable curve with \(q>0\) has \(v<0\), and every point with \(q<0\) has \(v>0\). Its forward trajectory therefore stays in the small \(q\) interval, monotonically approaches zero and converges to the saddle. It also solves the modified equation along this full trajectory, hence belongs to its stable graph. Conversely the modified stable graph restricted to the interval stays there in forward logarithmic time, so it belongs to the actual critical-arrival curve. Their derivatives and the coefficients
\(a_X=-1-s_-'\), \(a_Y=-1-s_+'\) have global bounds from the nonlinear comparison graph construction. In detail put \(m=2.99\), \(M=3.01\),
\(\beta_k=(1+\sqrt{1+4k})/2\) and \(\gamma_k=(-1+\sqrt{1+4k})/2\). On \(q>0\) the equations for \(w=-s_-\) and \(z=s_+\) are \(w'=1+\widetilde F/w,\ z'=-1+\widetilde F/z\). Their affine inward comparison barriers give
\(\beta_m q\le w\le\beta_M q,\ \gamma_m q\le z\le\gamma_M q\).
Reflection gives the same bounds on the negative half-line. It follows that
\[
 a_X\in[m/\beta_M,M/\beta_m],\qquad
 a_Y\in[-M/\gamma_m,-m/\gamma_M].
 \tag{4}
\]
Their derivatives of all positive orders are bounded, by differentiating the graph equations outside the local saddle and using linear growth of \(\widetilde F,s_\pm\). The local smooth graph theorem supplies the bounded derivatives on a compact neighborhood of the saddle. In particular \(s_-'\) is uniformly negative and \(s_+'\) positive, and \(s_+'-s_-'\) has strictly positive lower bound. Denote the respective lower and upper bounds for \(a_X,a_Y\) by \(a_\pm,b_\pm\). The rational constants in (4) imply \(2a_-+1>3.4\) and \(-2b_+-1>3.4\).

## Compensation of the actual first-subleading scalar coefficient

Fix a transverse index \(n\) and either end. Extend the local diagonal scalar coefficients \(D_{1,nn},D_{2,nn},D_{5/4,nn}\) smoothly by compact longitudinal symbols, retaining them on a neighborhood of the local saddle chart. Write them as \(p_1,p_2,p_{5/4}\). In particular the first correction \(p_1\) includes the scalar lower terms and the actual oscillator eigenvalue. Let
\[
 \widetilde p_{n,h}
 =a\pi^2-\tfrac34\pi+\widetilde V(q)
          +\sqrt h p_1+h p_2+h^{5/4}p_{5/4},
 \qquad
 \widetilde V'=-(\widetilde F+3/4)/(2a).
\]
Its principal scalar symbol agrees with (1) near the saddle, after choosing the potential constant. The extended symbol is real, its potential has at most quadratic growth and bounded derivatives of order two and higher, and its added terms are smooth compact symbols. All scalar operator identities below are first computed on Schwartz functions on finite \(\sigma\) intervals. The modified polynomial-growth scalar generator on such intervals preserves Schwartz functions. One proof uses finite Hermite approximations and the usual integer oscillator-moment estimates for the real quadratic-growth kinetic and potential, together with the compact perturbation operators whose commutators with the powers of the oscillator give the same relative bounds. These estimates also give the usual graph approximation for differentiating bounded operator expectations.

Put \(Z_X=v-s_-(q)\), \(Z_Y=v-s_+(q)\) at the symbol level. At leading order, with the explicit \(-\pi\) derivative included, their operator Heisenberg equations are exactly
\({\cal D}_0 Z_X=\{a_X,Z_X\}_+/2\) and
\({\cal D}_0 Z_Y=\{a_Y,Z_Y\}_+/2\), where \(\{L,Z\}_+=LZ+ZL\). This follows since the kinetic in (1) is quadratic and \({\cal D}_0 s(q)=(s'v+vs')/2\) exactly in Weyl order.

The first-subleading symbol defect for each \(Z\) is \(R_Z(q,\pi)=\{Z,p_1\}\), with the Poisson bracket convention \(\{q,p_1\}=\partial_\pi p_1\). Its restriction to the associated graph is \(R_Z(q,\pi_s(q))\), where \(\pi_s=(s(q)+3/4)/(2a)\). Define the bounded smooth corrections \(f_Z(q)\) by
\[
 s(q)f_Z'(q)-(a_Z(q)+1/2)f_Z(q)=-R_Z(q,\pi_s(q)).
 \tag{5}
\]
For \(Z_X\), the \(q\)-flow of \(s_-\) contracts globally forward, and \(a_X+1/2>0\). The bounded solution is the forward integral of \(R_X\) along that flow, with weight \(\exp(-\int_0^t(a_X+1/2))\). For \(Z_Y\), use the backward contracting flow of \(s_+\) and the negative coefficient \(a_Y+1/2\), taking the negative integral with weight \(\exp(\int_0^t(a_Y+1/2))\) along that backward flow. Both converge absolutely. All fixed derivatives of the flow in the initial position are bounded and decay for positive time in the chosen contracting direction. This follows by differentiating the scalar variational equation, whose homogeneous coefficient is uniformly negative, and induction on derivative order. Differentiating the integral thus gives bounded fixed-order derivatives of both \(f_Z\). The signs in (5) include the explicit derivative \(\partial_\sigma\sqrt h=-\sqrt h/2\).

Set \(Z_{X,h}=Z_X^w+\sqrt h f_X(q)\), \(Z_{Y,h}=Z_Y^w+\sqrt h f_Y(q)\). Each is self-adjoint by its scalar gauge equivalence to \(2ahD_q\). After inserting (5), the first-subleading defect vanishes on its graph and factors as \(r_Z(q,\pi) Z\), with \(r_Z\) smooth and bounded with all fixed derivatives. Explicitly this factor is the integral divided difference of \(R_Z\) between \(\pi\) and \(\pi_s\), divided by \(2a\), plus \(f_Z'\). The bounded derivatives follow from the compact support of \(p_1\), the bounded graph derivatives and the integral formula. Weyl symmetrizing \(r_Z^w Z\) incurs only the second-order \(h^2\) product remainder, since the first terms cancel. The first commutator of compact \(p_1\) with the linear-momentum scalar-gauge \(Z\), divided by \(h\), equals its Poisson bracket up to bounded \(O(h^2)\). All contributions from the \(hp_2\) and higher compact terms, and from using the corrected \(Z_{h}\) in place of \(Z\) in the factor, are bounded \(O(h)\). Therefore on the comparison Schwartz core the exact derivative is
\[
 {\cal D}Z_{h}=\tfrac12\{A_{Z,h},Z_{h}\}_++E_{Z,h},
 \qquad A_{Z,h}=a_Z+\sqrt h\,r_Z^w,\qquad
 \|E_{Z,h}\|\le C_n h .\tag{6}
\]
The coefficients \(A_{Z,h}\) are real self-adjoint bounded operators and their lower and upper bounds differ from (4) by \(O(\sqrt h)\). Their double commutators with \(Z_h\) are \(O(h^2)\) in operator norm, since \(Z_h\) is linear momentum plus a smooth multiplication operator with bounded derivatives. This also follows from two Weyl commutator expansions on the bounded smooth symbol \(r_Z\). Consequently
\[
 {\cal D} Z_h^2=2Z_h A_{Z,h}Z_h+\tfrac12[Z_h,[Z_h,A_{Z,h}]]
                         +\{Z_h,E_{Z,h}\}_+ . \tag{7}
\]
In particular the order-\(\sqrt h\) correction has become multiplicative in \(Z_h\), with an order-\(h\) bounded residual. This is the compensation needed at the quantum resolvent scale.

## Bounded logarithmic uncertainty inequalities

For fixed \(\alpha>0\) and \(R>0\), with \(\alpha h<R^2\), define the bounded nonnegative function of the self-adjoint \(Z_h\)
\[
 {\cal F}_h(Z_h)=
 \int_{\alpha h}^{R^2}\left(s^{-1}-(Z_h^2+s)^{-1}\right)\,ds.
\]
It lies between zero and \(L_{\max}=\log(R^2/(\alpha h))\).
On Schwartz functions the derivative of the resolvent \(R_s=(Z_h^2+s)^{-1}\) is given by
\({\cal D}R_s=-R_s({\cal D}Z_h^2)R_s\) for fixed \(s\), from the inverse identity. The operator \(Z_h\) is a scalar gauge transform of constant momentum with a smooth at-most-quadratic phase, so these resolvents preserve Schwartz functions at each finite \(\sigma\). The lower integral endpoint \(\alpha h\) contributes \(Z_h^2/(Z_h^2+\alpha h)\). In (7) the double commutator is controlled by \(h^2\int_{\alpha h}^{R^2}s^{-2}ds=O_\alpha(h)\). The error involving \(E_{Z,h}\) is bounded by
\(Ch\int_{\alpha h}^{R^2}s^{-3/2}ds=O_\alpha(\sqrt h)\), using \(\|Z_h R_s\|\le (2\sqrt s)^{-1}\) and \(\|R_s\|\le s^{-1}\).
Thus the comparison Heisenberg derivatives satisfy bounded quadratic-form inequalities
\[
 \begin{split}
 {\cal D}{\cal F}_h(Z_{X,h})
 &\ge (2a_-+1)\frac{Z_{X,h}^2}{Z_{X,h}^2+\alpha h}
             -2a_+\frac{Z_{X,h}^2}{Z_{X,h}^2+R^2}
             -C_{n,\alpha}\sqrt h,\\
 {\cal D}{\cal F}_h(Z_{Y,h})
 &\le (2b_++1)\frac{Z_{Y,h}^2}{Z_{Y,h}^2+\alpha h}
             -2b_-\frac{Z_{Y,h}^2}{Z_{Y,h}^2+R^2}
             +C_{n,\alpha}\sqrt h .
 \end{split} \tag{8}
\]
The errors include the small change of the coefficient bounds in (6). Resolvent differentiation and the finite integral are legitimate on the common scalar core, and the resulting inequalities extend to Hilbert vectors by the displayed bounded estimates.

The two corrected scalar-gauge momenta obey a uniform uncertainty inequality. In their Fourier representations, the change-of-gauge kernel has an oscillatory phase whose \(q\) second derivative, before multiplying by \((2ah)^{-1}\), is \(s_+'-s_-'\) plus a uniformly \(O(\sqrt h)\) correction. This stays positively bounded away from zero. The absolute oscillatory-integral bound \(C\sqrt h\) follows by splitting where the phase derivative has absolute value below \(\sqrt h\), whose length is \(O(\sqrt h)\), and integrating by parts on the two other intervals using monotonicity of the phase derivative. Therefore the full normalized kernel is \(O(h^{-1/2})\). The Hilbert–Schmidt bound between restricted momentum windows of radius \(L\sqrt{\alpha h}\) is at most \(C L\sqrt\alpha\), uniformly. If \(E_X,E_Y\) are these spectral projections, the elementary bound \(\|E_X+E_Y\|\le1+\|E_XE_Y\|\) gives
\[
 \frac{Z_{X,h}^2}{Z_{X,h}^2+\alpha h}
 +\frac{Z_{Y,h}^2}{Z_{Y,h}^2+\alpha h}\ \ge\ \tfrac9{10}1
 \tag{9}
\]
by first taking \(L\) large and then \(\alpha\) sufficiently small. Indeed each ratio is at least \(L^2/(1+L^2)\) on the corresponding window's complement. These constants can be chosen uniformly over both ends and any fixed finite set of transverse channels, since its corrections are bounded.

Define
\[
 L_{n,h}={\cal F}_h(Z_{X,h})-{\cal F}_h(Z_{Y,h})+L_{\max}.
\]
It is positive and \(L_{n,h}\le2L_{\max}=2\sigma+C_{\alpha,R}\). By (8), (9) and (4), its derivative is at least \(1+3.4(0.9)\) minus the two large-coordinate ratios with denominators \(Z_h^2+R^2\), and a bounded \(O(\sqrt h)\) error. The positive scalar \(1\) is the derivative of \(L_{\max}\).

## A positive cutoff for the actual stable curve

Choose a real compact longitudinal symbol \(0\le\lambda(q,\pi)\le1\), equal to one on a small neighborhood of the scaled saddle \((q,v)=(0,0)\), in both reflected charts. It can have product form \(\chi(q)\eta(\pi)\), where \(\chi\) is even, nonincreasing on \(q>0\), and supported inside the neighborhood on which \(\widetilde F=F\). The momentum cutoff \(\eta\) equals one on a neighborhood of the stable graph over the support of \(\chi\); take its support compact. Let \(\Lambda=\lambda^w\) with smooth position guards on both sides equal to one near its symbol support. The guards have compact \(q\) support in the same local chart. They ensure exact physical smoothness and support away from \(x=0\). Their insertion changes the local symbol identities by arbitrarily high semiclassical-order operator remainders, by the disjoint-support Weyl composition expansion.

The leading scalar derivative \(b\) of \(\lambda\) along (2) is nonnegative on a neighborhood of the stable graph. In the region where \(\chi'\ne0\), the stable \(v=s_-(q)\) has sign opposite \(q\), and \(\chi'v\ge0\) with the same sign in a fixed nearby open region. Where \(\chi'=0,\eta=1\), the derivative vanishes identically. The momentum cutoff transitions are separated from the stable graph. Consequently write \(b=b_{\rm good}+b_{\rm bad}\) with smooth compact symbols, \(\lambda b_{\rm good}\ge0\) pointwise, and \(b_{\rm bad}\) supported in a compact set away from the stable curve. To make such a splitting, use a smooth partition covering the neighborhood with the sign property and its compact complement. The actual comparison derivative \(B_h={\cal D}\Lambda\) is \(\operatorname{Op}_h^w(b)+O(\sqrt h)\) in operator norm, by the real scalar symbol expansion, including \(-\pi\partial_\pi\lambda\).

For the large-coordinate ratios in (8), \(\|Z_h\Lambda z\|\le C\|\Lambda z\|+O(h^L)\|z\|\) for arbitrarily large fixed \(L\). Replace the first-order \(Z_h\) by a bounded smooth symbol agreeing on the compact symbol support of \(\Lambda\), and use the symbolic product with the latter. Choose fixed \(R\) sufficiently large so their contribution to the derivative on \(\Lambda z\) is at most \(0.3\|\Lambda z\|^2+O(h^L)\|z\|^2\), using \(Z^2/(Z^2+R^2)\le Z^2/R^2\). It follows from (8)–(9), with \(h\) small, that
\[
 \langle\Lambda z,({\cal D}L_{n,h})\Lambda z\rangle
  \ge \tfrac72\|\Lambda z\|^2-O(h^L)\|z\|^2 .
 \tag{10}
\]

We transfer this comparison observable to the actual finite-channel chart. On the compact support of \(\Lambda\), construct the finite-band correction column
\[
 J_{n,h}=\phi_n+\sqrt h\,C_{2,\cdot n}^w+
                         h^{3/4} C_{5/4,\cdot n}^w,\qquad
 C_{j,mn}=-\frac{D_{j,mn}}
       {e^{2(q+q_*)}(b_m-b_n)}\quad (m\ne n),
 \quad C_{j,nn}=0 .
\]
Use smooth compact extensions with position guards. This is the same nonzero-gap correction as on a compact regular-flow tube. The spectral gap is separated from zero here. The leading pointwise off-diagonal terms cancel, scalar principal Weyl commutators gain a factor \(h\), and the explicit derivative of \(J_{n,h}\) including its quantization parameter has size \(O(\sqrt h)\). Thus
\[
 (P_h^{\rm log}J_{n,h}-J_{n,h}\widetilde p_{n,h}^w
                                  -ih\partial_\sigma J_{n,h})\Lambda
       =O(h^{3/2}) \tag{11}
\]
in operator norm. Actual and comparison symbols agree to the required order on the compact chart. Composing the unbounded polynomial difference outside it with the guarded cutoff gives arbitrarily high-order smallness by the smooth disjoint-support expansion. The physical support guards ensure that the differential expression in this calculation is strictly an interior expression, away from the coordinate endpoint \(x=0\).

Denote by \(z_{n,h}=J_{n,h}^*w_\sigma\) the resulting scalar component in a given end. Every compact longitudinal symbol supported off the stable curve satisfies
\[
 \|b_*^w z_{n,h}\|\le C h^{1/4}. \tag{12}
\]
This is the previous regular and earlier-escaping classification estimate applied in the fixed longitudinal \((X,P)\) chart. Its least exponent on compact regions, for fixed transverse channels, is \(1/4\). The fixed logarithmic point transformation takes compact symbols away from the stable graph to compact symbols away from that curve in \((X,P)\), with the usual finite local Weyl expansion. The \(O(\sqrt h)\) bounded correction in \(J_{n,h}^*\) adds no larger error to (12).

For completeness, the cutoff terms in the derivative can be controlled despite the \(\log(1/h)\) growth of \(L_{n,h}\). For every fixed compact smooth scalar operator \(B\), the commutator \([Z_h,B]\) is \(O(h)\) in norm. Its resolvent commutator formula gives \([{\cal F}_h(Z_h),B]=O(\sqrt h)\), by integrating the bound \(Chs^{-3/2}\) from \(\alpha h\) to \(R^2\). Hence \([L_{n,h},B]=O(\sqrt h)\). The positive square root satisfies
\(\|[L_{n,h}^{1/2},B]\|\le C\|B\|^{1/2}\|[L_{n,h},B]\|^{1/2}=O(h^{1/4})\).
This follows directly from the integral representation
\(\sqrt L=\pi^{-1}\int_0^\infty t^{-1/2}L(L+t)^{-1}dt\), splitting the commutator bound between \(2\|B\|\) and \(\|[L,B]\|/t\).

With \(B_{\rm good}=b_{\rm good}^w\), the pairing of
\(B_{\rm good}L_{n,h}\Lambda+\Lambda L_{n,h}B_{\rm good}\)
differs by \(O(h^{1/4}(1+\sigma))\) in operator norm from that of
\(L_{n,h}^{1/2}(B_{\rm good}\Lambda+\Lambda B_{\rm good})L_{n,h}^{1/2}\).
The middle self-adjoint operator is bounded below by \(-Ch\), by its nonnegative principal symbol \(2\lambda b_{\rm good}\). For example the anti-Wick positivity estimate and the bounded second symbol derivatives give this \(O(h)\) lower loss. Thus the good contribution is bounded below by an integrable \(O(h^{1/4}(1+\sigma))\) negative error. For the bad part, (12) directly bounds its pairings with \(L_{n,h}\Lambda\) by \(Ch^{1/4}(1+\sigma)\), on the actual entrance. The \(O(\sqrt h)\) remainder in \(B_h\) gives the same or smaller error.

Now use the actual nonnegative test observable \(J_{n,h}\Lambda L_{n,h}\Lambda J_{n,h}^*\). Differentiating its expectation in the weak actual equation is justified on every finite strict \(\sigma\) interval. After returning to physical coordinates, its guards give smooth compact longitudinal supports away from zero on both kernel variables, and finite transverse oscillator range. More explicitly, the two guarded cutoffs have smooth kernels of compact longitudinal support. Sandwiching the bounded operator \(L_{n,h}\) between them gives a smooth kernel: each mixed derivative in the two exterior variables pairs the corresponding cutoff-kernel derivatives through \(L_{n,h}\), bounded by the product of their Hilbert norms. For the time derivative, the scalar gauge represents \(Z_h\) by \(2ahD_q\) plus a smooth gauge phase. On each compact strict \(\sigma\) interval the gauge and its differentiated coefficients on guarded supports have finite bounds, while the lower endpoint \(\alpha h\) of the resolvent integral is bounded away from zero. In the Fourier multiplier representation between the smoothing kernels, differentiation in \(\sigma\) therefore gives continuous smooth kernels as well. The correction columns and their derivatives are finite transverse bands with guarded compact smooth kernels aside from their constant-channel inclusion, and preserve these properties. Thus on each finite strict interval the full physical test observable \(M\) and \(\partial_\sigma M\) have Schwartz kernels in the two physical variables, continuously in time.

Let \(P_K^{\rm phys}\) denote the total physical Hermite projection and \(W=1+N_1+N_2\). For every fixed integer \(m\), \(W^m M W^m\) and \(W^m(\partial_\sigma M)W^m\) are Hilbert–Schmidt, continuously on that interval. The projections commute with \(W\), and the strong limit \(P_K^{\rm phys}\to1\) converges uniformly on compact Hilbert–Schmidt families on both sides. Consequently \(M_K=P_K^{\rm phys}MP_K^{\rm phys}\) and its derivative converge in operator norm, including after multiplication by \(W^2\) on either side. The actual polynomial generator has uniformly bounded \(A(t)W^{-2}\) and \(W^{-2}A(t)\) on that compact time interval. It follows that \(A(t)(M-M_K)\) and \((M-M_K)A(t)\) tend uniformly to zero in operator norm. The same statement holds for the reverse time scalar coefficient multiplying the generator. The ordinary finite-coordinate product identities therefore converge to the expectation derivative identity by integration, using the bounded actual weak trajectory. No instantaneous maximal-domain regularity of the actual path is required. Algebraically (11) compares its Heisenberg derivative to the conjugation by \(J_{n,h}\) of the scalar derivative of \(\Lambda L_{n,h}\Lambda\), with bounded error \(O(\sqrt h(1+\sigma))\). Equations (10) and the good/bad cutoff estimates give
\[
 \frac d{d\sigma}
 \langle w_\sigma,J_{n,h}\Lambda L_{n,h}\Lambda J_{n,h}^*w_\sigma\rangle
 \ \ge\ \tfrac72\|\Lambda z_{n,h}\|^2
                    -C_n h^{1/4}(1+\sigma). \tag{13}
\]
This argument involves actual weak dynamics rather than propagation of a separately postulated saddle state.

Sum the observables over both longitudinal ends and \(0\le n\le N\), for a fixed \(N\). Denote their summed expectation by \(\mathcal M(\sigma)\) and let
\[
 a_N(\sigma)=\sum_{\pm,\,0\le n\le N}
                      \|\Lambda_\pm z_{n,h,\pm}\|^2 .
\]
The constant \(C_{\alpha,R}\) below may be enlarged to cover the finitely many channels. Since each \(L_{n,h}\) is positive and bounded by \(2\sigma+C_{\alpha,R}\), its expectation upper bound uses exactly the same localized mass as (13):
\[
 0\le\mathcal M(\sigma)\le (2\sigma+C_{\alpha,R})a_N(\sigma),
 \qquad
 \mathcal M'(\sigma)\ge\tfrac72 a_N(\sigma)-e_N(\sigma),
 \qquad
 e_N(\sigma)\le C_N(1+\sigma)e^{-\sigma/4}. \tag{14}
\]
The combined correction operator on the retained input levels is \(1+O_N(\sqrt h)\) in norm, compared to their fixed isometric inclusion. The cutoffs have norm at most \(1+Ch\), from \(0\le\lambda\le1\) and the Weyl positivity estimate. Therefore \(a_N(\sigma)\) stays bounded, and \(\mathcal M(\sigma)=O(\sigma)\).

The first estimate in (14) sharpens the derivative lower bound to
\[
 \mathcal M'(\sigma)\ge
     \frac{7/2}{2\sigma+C_{\alpha,R}}\mathcal M(\sigma)-e_N(\sigma) .
\]
For sufficiently large \(\sigma\), define \(j(\sigma)=(2\sigma+C_{\alpha,R})^{-7/4}\). Then \((j\mathcal M)'\ge-j e_N\). Since \(\mathcal M=O(\sigma)\), \(j\mathcal M\to0\) as \(\sigma\to\infty\). Integrating this inequality from \(\sigma\) to infinity gives
\[
 0\le\mathcal M(\sigma)
   \le j(\sigma)^{-1}\int_\sigma^\infty j(t)e_N(t)\,dt
   \le C_N(1+\sigma)e^{-\sigma/4}.
\]
The last estimate follows since \(j\) is decreasing, and direct integration bounds the exponentially decreasing error. In particular \(\mathcal M(\sigma)\to0\). Integrating the second inequality in (14) to infinity now gives the stronger tail bound
\[
 \int_\sigma^\infty a_N(t)\,dt
     \le \tfrac27\left(\int_\sigma^\infty e_N(t)\,dt
                                     -\mathcal M(\sigma)\right)
     \le C_N(1+\sigma)e^{-\sigma/4}.  \tag{15}
\]
Replacing the corrected components by the projections of the actual \(w_{\sigma,\pm}\) changes the squared detected norm by \(O_N(\sqrt h)\), integrable with a smaller tail bound. Thus (15) holds also for the actual localized finite-channel mass
\[
 \widetilde a_N(\sigma)=
             \sum_\pm\|\Lambda_\pm\Pi_N w_{\sigma,\pm}\|^2 .
\]
The two cutoffs equal one on fixed small saddle neighborhoods. All constants may depend on the fixed finite set of transverse channels.

## Pointwise vanishing on the entire compact critical scale

Return to the scaled pair \((X,P)\) with parameter \(h\) and write \(v_h=\mathcal D_h u(c+h)\). Let \(\chi\) be any real smooth compact phase-space cutoff and let \(\Pi_N\) be any fixed finite transverse projection. Put
\[
 A_h=\chi^w\otimes\Pi_N,\qquad
 m_h=\|A_h v_h\|^2,\qquad
 g_h=\mathcal D_h^{-1}A_h^* A_h v_h .
\]
The operators \(A_h\) have bounded norm, and \(\|g_h\|\le C\sqrt{m_h}\).

By the preceding classification estimate, \(g_h\) can be localized, with error \(O(h^{1/4})\) in physical Hilbert norm, to any prescribed fixed neighborhood of the compact portion of the critical-arrival stable curves meeting the support of \(\chi\). More precisely choose a compact cutoff \(\chi_s\) supported in that neighborhood, equal to one near this compact stable portion. In the finite symbolic product \((1-\chi_s)^w\chi^w{}^*\chi^w\), all retained terms are supported in a compact set separated from the stable curves. The earlier two-region exclusion gives \(O(h^{1/4})\) on the actual entrance state in those finite channels, with the sufficiently high-order composition remainder smaller. Thus \(g_h\) differs from the vector \(\mathcal D_h^{-1}(\chi_s^w\otimes\Pi_N)\mathcal D_h g_h\) by \(O(h^{1/4})\). If the support does not meet the stable curves, the classification estimate already gives the required vanishing directly.

Every compact stable portion is separated from \(X=0\), because the stable graph for \(q<0\) has \(v>0\), and hence \(XP>3/(8a)\) in the positive-position chart. Therefore its logarithmic phase coordinates are bounded. Its classical log flow converges uniformly to the saddle on that compact portion, by the stable-curve classification and smooth local stable dynamics. Choose \(\Delta>0\) fixed so that all its images for log durations \(d\in[\Delta,\Delta+1]\) lie in the interiors of the neighborhoods where the saddle cutoffs in (15) equal one. Shrink the support neighborhood for \(\chi_s\), if necessary, so that all its images under these finite-time flows remain in the same interiors. This follows by uniform continuous dependence on the compact collection of time intervals and initial data. Both reflected ends can be treated using a common \(\Delta\).

For \(h'=he^{-d}\), denote the actual reversed contraction by
\[
 R_{h,d}=V(c+h,c+h')^* .
\]
On the compact stable-neighborhood localized vector just constructed, the previous finite-channel diagonal propagation with its two gap corrections approximates this reversed contraction up to \(O(\sqrt h)\) in norm. In the constant-\(h\) scaling the flow segment is compact from \(\tau=1\) to \(e^{-d}>0\), separated from \(X=0\), uniformly over \(d\in[\Delta,\Delta+1]\). The local scalar propagators and their microlocal localization estimates therefore have uniform constants on these segments. They transport the finite transverse channels and the prescribed phase-space neighborhood, with \(O(\sqrt h)\) channel-conjugation and divided residual errors. At the end, the physical dilation at \(h'\) changes the scaled variables by \(X'=e^{-3d/4}X,\ P'=e^{-d/4}P\), with corresponding semiclassical parameter \(h'\). This is exactly the logarithmic-coordinate flow used to choose \(\Delta\), and its linear change of scaled variables preserves the stated microlocal cutoffs. The final point transformation into the logarithmic chart is fixed. The usual local Weyl expansion and scalar localization show that the appropriate saddle cutoff acts as identity on the propagated vector, up to arbitrarily high-order microlocal error. These errors are uniform in the fixed \(d\)-interval.

Let \(\mathcal B_{h'}\) denote the physical self-adjoint operator corresponding to \(\Lambda_\pm\Pi_N\) in the two orthogonal end charts, extended by zero outside their guarded position regions. Thus
\(\|\mathcal B_{h'}u(c+h')\|^2=\widetilde a_N(-\log h')\).
The compact propagation estimate, contractivity on the \(O(h^{1/4})\) omitted part of \(g_h\), and the preceding cutoffs give
\[
 \|(1-\mathcal B_{h'})R_{h,d}g_h\|\le C_{\chi,N,\Delta}h^{1/4}
          \qquad(\Delta\le d\le\Delta+1). \tag{16}
\]

Crucially, it is unnecessary to estimate the other parts of the entrance state under this evolution. The actual forward homogeneous identity is \(u(c+h)=V(c+h,c+h')u(c+h')\), so the overlap of the transported localized test is exact:
\[
 m_h=\langle g_h,u(c+h)\rangle
       =\langle R_{h,d}g_h,u(c+h')\rangle.
\]
Inserting the self-adjoint \(\mathcal B_{h'}\), using (16), the norm of \(g_h\) and contraction, yields
\[
 m_h\le C\sqrt{m_h}\sqrt{\widetilde a_N(\sigma+d)}
                  +C h^{1/4}
      \le\tfrac12m_h+C'\widetilde a_N(\sigma+d)+C h^{1/4},
 \qquad \sigma=-\log h .
\]
This uses only the overlap test and does not require the omitted entrance mass to be small. Integrate in \(d\) over the unit interval \([\Delta,\Delta+1]\), and apply the actual localized tail estimate (15). We obtain the pointwise bound
\[
 \boxed{\displaystyle
 \|(\chi^w\otimes\Pi_N)\mathcal D_hu(c+h)\|^2
            \le C_{\chi,N}(1+|\log h|)\,h^{1/4} . }\tag{17}
\]
It applies to every smooth compact longitudinal cutoff, including cutoffs meeting \(X=0\), and to every fixed finite transverse window.

In particular every subsequential semiclassical measure tested in finite transverse channels vanishes on all compact subsets of the longitudinal critical-scale phase plane. The hypothetical complementary critical direction, whose physical norm tends to one, would have to leave these compact sets or transverse occupation windows altogether. Indeed for each fixed \(\chi,N\) the norm of \((1-\chi^w\otimes\Pi_N)\mathcal D_hu(c+h)\) tends to one by (17). The actual polynomial gives this necessary escape of the remaining mass without an assumed maximal graph domain at the critical reading. Control of the high longitudinal or transverse tails is still required to exclude a nonzero critical record complement.

## Replay

The companion script reads the pinned actual critical coefficient producer, checks the exact first-subleading scaling and compensation algebra, and verifies the constants in (4), (10), (14) and the integrating-factor exponent of (15). A finite numerical fixture integrates the nonlinear graph-compensation equation for a smooth compact source on each locally contracting graph. It checks the resulting residual and the corrected uncertainty slope separation. The local operator derivative and pointwise norm exclusion above follow from the analytical proof.
