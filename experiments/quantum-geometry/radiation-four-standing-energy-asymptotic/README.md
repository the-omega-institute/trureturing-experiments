# Leading exponential energy of the exact four-standing radiation trace

The exact planar reduced energy on the four-standing critical rays has a universal large-amplitude coefficient. After the shape minimum is placed at zero, the integrated dimensionless trace magnitude obeys
\[
 \int_{-\pi}^{\pi}y_a(\theta)\,d\theta
   \ \sim\ \sqrt X e^{-aU(0)}\,\mathcal I ,
 \qquad \mathcal I=\int_{\mathbb R}Y(s)\,ds>0 .
\]
Here \(Y\) is specified by a one-dimensional limiting viscosity equation. The result holds uniformly on small compact normalized ray neighborhoods and compact positive intervals of the parameter \(X\) around the first threshold.

## A uniform upper bound

Write \(u=aU\), \(p=aP\), and \(y=r-w\), with \(r\) the smooth periodic primitive of the curved planar reduction. Work on one of the normalized ray neighborhoods on which the first harmonic dominates the derivative, \(U\) has its nondegenerate minimum at zero, and \(U(0)\le-b<0\). There are uniform positive constants such that on \([-\pi,\pi]\)
\[
 d\le U''(0)\le D,\qquad U(\theta)-U(0)\ge d'\theta^2,
 \qquad |U'(\theta)|\le D'|\theta|,\qquad
 |r'|\le C a^2\quad(a\ge1).
\]
The first harmonic dominance is strict by the exact critical-root enclosure. Compactness gives the quadratic lower bound away from the minimum, and Taylor's formula gives it near zero. Prior periodic comparison supplies the unique trace \(y\ge1\) on these neighborhoods for all sufficiently large \(a\). [Periodic negative trace](https://github.com/the-omega-institute/trureturing-experiments/blob/daaaff818a04c031dc319d10dfe0ab5f52a140e0/experiments/quantum-geometry/radiation-four-standing-periodic-trace/README.md) · [Uniform cone comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/6cf9c5135fd30f32e01c6f8548736795c78cb42a/experiments/quantum-geometry/radiation-four-standing-nontempered/README.md)

The exact constitutive law obeys
\[
 12\sqrt z\le R(z)\le9+12\sqrt z,\qquad z\ge0 .
\]
For the lower bound use \(z=\ell^2-\ell^{-1}\) and
\(\sqrt{\ell^2-\ell^{-1}}\le\ell-1/(2\ell^2)\) for \(\ell\ge1\).
For the upper bound the derivative of \(R(q^2)\) in \(q\ge0\) is
\(12q/\ell\le12\), with \(R(0)=9\).
The planar equation is \(y^2=V+R(A(w')^2)\) with
\(V=p^2+Xe^{-2u}(21(u')^2/4-3u'')\) and \(A=Xe^{-2u}/36\).

Put \(D_a=a+(u')^2\), \(S_a=\sqrt X e^{-u}\), and choose
\[
 y_+=K S_a\sqrt{D_a}+Ma^2
\]
with fixed large positive \(K,M\). Then \(w_-=r-y_+\) is a smooth subsolution. In detail,
\[
 \big|(S_a\sqrt{D_a})'\big|
 \le S_a\left(|u'|\sqrt{D_a}
        +\frac{|u'u''|}{\sqrt{D_a}}\right)
 \le C S_a D_a .
\]
Since \(|u''|\le Ca\) and \(|r'|\le C a^2\), the residual before subtraction of \(y_+^2\) is at most
\[
 V+R(A(w_-')^2)
 \le C(1+K)S_a^2 D_a+C a^2 S_a+C(1+a^2).
\]
Young's inequality absorbs \(C a^2 S_a\) into a fixed multiple of \(S_a^2D_a\) and a fixed multiple of \(a^4\). Choose \(K\) first, so that its squared coefficient absorbs the linear \(K\) term, then \(M\) for the remaining \(a^4\) terms. The subsolution has \(y_+\ge1\) for \(a\ge1\). Comparison in the proper extended equation yields \(w_-\le w\), or \(y\le y_+\).

## The limiting trace profile

Let \(L=aU''(0)\), \(B=\sqrt{XL}e^{-aU(0)}\), \(s=\sqrt L\theta\), and \(Y_a(s)=y(s/\sqrt L)/B\). The bound just proved gives
\[
 0\le Y_a(s)\le C(1+|s|)e^{-c s^2}+\frac{Ma^2}{B}
             \quad (|s|\le\pi\sqrt L).
\]
All constants are uniform on the chosen neighborhoods. On each compact \(s\)-interval the exact potential satisfies
\[
 B^{-2}V(s/\sqrt L)\longrightarrow
   e^{-s^2}\left(\tfrac{21}{4}s^2-3\right)=V_\infty(s),\qquad
 S_a(s/\sqrt L)\sqrt L/B\longrightarrow E(s)=e^{-s^2/2},
\]
and \(r'(s/\sqrt L)/(B\sqrt L)\to0\). The lower linear bound on \(R\) and the almost-everywhere equation bound \(|Y_a'|\) uniformly on each compact interval. Indeed the gradient enters as \(\big|Y_a'-r'/(B\sqrt L)\big|\) with coefficient \(2S_a\sqrt L/B\), which is bounded away from zero there. The remaining terms \(B^{-2}V\) and \(Y_a^2\) are bounded. Absolute continuity gives local uniform Lipschitz control.

For each locally uniformly converging subsequence, viscosity stability applied to \(W_a=-Y_a\) gives the limit equation
\[
                    2E(s)|W'(s)|+V_\infty(s)-W(s)^2=0,\qquad W\le0 .
\]
To see the convergence of the equations, substitute \(w=r+BW_a\) before testing, then divide the residual by \(B^2\). The two linear constitutive bounds differ after division by at most \(9/B^2\). Smooth test functions therefore have uniformly convergent residuals on compacts, and the usual maximum and minimum test characterization passes to the limit. The upper bound gives Gaussian decay of \(W\), and the lower barrier from the periodic proof makes \(-W\) strictly positive on \(|s|\le11/10\). Outside this interval \(-W\ge\sqrt{V_\infty}>0\) follows from the pointwise lower bound \(Y_a^2\ge V/B^2\) there. [Viscosity stability and comparison](https://arxiv.org/abs/math/9207212)

There is at most one nonpositive decaying locally Lipschitz viscosity solution. For two such solutions \(W_1,W_2\), a positive supremum of \(W_1-W_2\) is attained in a compact interval by decay. Maximize \(W_1(s)-W_2(t)-(s-t)^2/(2\varepsilon)\) on a slightly larger compact interval with boundary values below this positive maximum. The maximizing arguments approach a common point of positive difference. Local Lipschitz bounds give bounded test slopes, and the sub- and supersolution inequalities imply
\[
 -W_1(s)^2+W_2(t)^2
      \le V_\infty(t)-V_\infty(s)+2\big(E(t)-E(s)\big)|(s-t)/\varepsilon| .
\]
In the limit the right side vanishes, whereas \(-W_1^2+W_2^2>0\) because \(W_2<W_1\le0\). Interchanging their roles proves equality. Compactness now gives local convergence of the entire family to \(Y=-W\). The same sequential argument with varying normalized data in the compact neighborhoods and varying \(X\) in its compact interval gives uniform convergence on each fixed compact \(s\)-set. All limiting equations and uniqueness properties are independent of the choice of normalized coefficients.

## A single positive turning point

The profile is even by uniqueness. Its only contact with the rest-energy bound on \(s>0\) occurs at
\[
 s_*=\sqrt{11/7},\qquad
 Y(s_*)=\sqrt{21/4}\,e^{-11/14}.
\]
Indeed \(G=Y^2-V_\infty\ge0\) by the almost-everywhere equation and continuity. At a zero of \(G\), integrating \(|Y'|=G/(2E)\) shows that \(Y\) is differentiable there with derivative zero. Hence \(G'=0\) at that zero and \(V_\infty'=0\). The potential derivative is \(s e^{-s^2}(33-21s^2)/2\), with a single root on \(s>0\). Conversely, evenness and decay give a positive maximum of \(Y\) at an interior point. Such a point is away from zero because \(V_\infty(0)<0\) and a local maximum of \(Y\) would give a forbidden constant lower test for \(W=-Y\). At the positive maximum the constant lower test implies \(G\le0\), so \(G=0\). In particular its location and value are the displayed ones. On either side of \(s_*\) in \(s>0\), a local maximum is forbidden by the viscosity lower test. On \((0,s_*)\) any failure of monotone increase would give an earlier interior maximum, since \(Y\) increases initially and reaches its strict global maximum at \(s_*\). On \((s_*,\infty)\) an increase would give a later interior maximum since \(Y\) decays to zero. The positive continuous derivative magnitude away from the turning point then gives the classical equations
\[
 Y'=\frac{Y^2-V_\infty}{2E}\ \text{on }(0,s_*),
 \qquad
 Y'=-\frac{Y^2-V_\infty}{2E}\ \text{on }(s_*,\infty).
\]
For the initial increase, \(G>0\) near zero implies that \(W\) has no local minimum there. Reflection gives that \(W\) is nonincreasing to the right, and its nonzero derivative magnitude gives strict decrease. This is the same lower-test argument as at the finite-amplitude corner. The classical equations and the turning data give a scalar initial value characterization of \(\mathcal I\).

## Quadrature for the universal profile

Write \(f=Y/E\) and \(f_*=\sqrt{21}/2\). The left differential equation for \(f\) has the exact solution \(3s/2\) and the right differential equation has the exact solution \(-3s/2\). For the difference from these solutions the equations are \(g'=(5/2)sg+g^2/2\) on the left and \(g'=(5/2)sg-g^2/2\) on the right. In each case the difference is positive at \(s_*\). Taking reciprocals and solving the linear equations gives
\[
 \begin{aligned}
 f(s)&=\tfrac32s+
 \frac{e^{5s^2/4}}{e^{5s_*^2/4}/(f_*-\tfrac32s_*)+
                       \tfrac12\int_s^{s_*} e^{5v^2/4}\,dv},
                                  &&0\le s\le s_*,\\
 f(s)&=-\tfrac32s+
 \frac{e^{5s^2/4}}{e^{5s_*^2/4}/(f_*+\tfrac32s_*)+
                       \tfrac12\int_{s_*}^s e^{5v^2/4}\,dv},
                                  &&s\ge s_* .
 \end{aligned}
\]
The denominator on the first line is positive because \(f_*^2-(3s_*/2)^2=12/7>0\). The second denominator is also positive. The formulas extend throughout their stated intervals by uniqueness of the scalar initial value problems. In particular \(Y(0)>0\). Differentiating the numerator and denominator of the growing integral ratio, or using one integration by parts outside a fixed core, gives \(f(s)/s\to7/2\) at infinity. The corresponding Gaussian tail is integrable.

At the finite-amplitude corner both one-sided speeds have the same square \(v_a^2\), with \(1-v_a^2=\ell_a^{-3}\). The exact equation and the profile convergence give \(R(z_a)/B^2\to Y(0)^2+3\). Since \(R(z_a)=12\ell_a-3\ell_a^{-2}\), the speed deficit satisfies
\[
 B^6(1-v_a^2)\longrightarrow
                    \left(\frac{12}{Y(0)^2+3}\right)^3 .
\]
All quantities are dimensionless, and the original \(B\) contains the prescribed scale and curvature at the minimum.

## The integrated asymptotic

Extend \(Y_a\) by zero off \([-\pi\sqrt L,\pi\sqrt L]\) for integration. The Gaussian part of the bound has uniformly small integrated tails. The added constant contributes at most \(C a^{5/2}/B\) to the total integral, which tends to zero. Consequently
\(\int Y_a\to\int Y=\mathcal I\) uniformly. The core lower barrier makes this constant positive. Changing variables gives the claimed leading asymptotic, since \(B/\sqrt L=\sqrt X e^{-aU(0)}\). The exact reduced conformal Hamiltonian multiplies this integral by the same positive normalization of the fixed slice and transverse periods. [Reduced conformal Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

## Replay

The standard-library replay checks the two Riccati rows, the turning data and the quadrature on two meshes. The printed integral is a numerical diagnostic. The existence, uniqueness and integrated limit follow from the analytic comparison and bounds.

`python3 ch39-radiation-four-standing-energy-asymptotic.py`
