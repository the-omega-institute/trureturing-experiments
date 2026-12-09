# Sharp weak-rate separation at four late holds

For four equally spaced late holds, an optimized affine contrast gives the exact first-order minimax discrepancy between an exponential return probability and a finite spectrum. The contrast is valid over the full supported frequency band. A physical three-frequency family approaches its bound as the reference decay rate tends to zero. This refines the conservative coefficients of the [four-hold survival experiment](four-hold-survival.md).

## Setup and sharp coefficient

Use phase time \(y=2B\tau\) where \(\tau\) is physical hold time and \(B>0\) bounds half the diameter of the supported excitation frequencies. Let \(y_j=u+jd\), \(0\le j\le3\), with \(d>0\), \(u\ge\pi/2\) and \(u+3d\le\pi\). The normalized spectrum obeys \(|v_i|\le1\), \(w_i\ge0\), and \(\sum_iw_i=1\). Its survival loss is
\[
L(y)=1-\left|\sum_i w_i e^{-iv_i y/2}\right|^2
=\sum_{i,j}w_iw_jD(\beta_{ij}y),\qquad
D(x)=1-\cos x,\quad \beta_{ij}=|v_i-v_j|/2.
\]
Consider the local exponential failure mean \(Q_M(y)=b_M+v_M[1-P_u e^{-\alpha(y-u)}]\), with \(\alpha=a_{\rm amp}/B>0\), \(0<P_u\le1\) and \(v_M>0\). The closed mean is \(Q_C(y)=b_C+v_C L(y)\). Offsets and gains are constant across the four holds. The physical ranges are \(b\ge0\), \(v\ge0\), \(b+v\le1\) in each model.

Define
\[
a_0=u+d/2,\quad r=d/a_0,\quad J=\frac{\sin(a_0+d)}{\sin a_0},
\quad q=2D(d)J,\quad
\kappa_*=\frac{q}{r+1-J},\quad \varepsilon_*=\kappa_* r.
\]
The optimized contrast uses the step-\(d\) forward difference \(\Delta\):
\[
T_*=\Delta^3-\kappa_*\Delta^2+\varepsilon_*\Delta,\qquad
S_*=8+4\kappa_*+2\varepsilon_*,\qquad
K_*=\frac{\varepsilon_* d}{S_*}.
\]
The coefficients of \(T_*\) on the four holds are \((-1-\kappa_*-\varepsilon_*,\,3+2\kappa_*+\varepsilon_*,\,-3-\kappa_*,\,1)\). They sum to zero and have absolute sum \(S_*\). Every closed model satisfies \(T_*Q_C\le0\), while
\[
T_*Q_M=v_M P_u p(p^2+\kappa_*p+\varepsilon_*),\qquad p=1-e^{-\alpha d}.
\]
Consequently for every rate its four-hold error is at least
\[
\max_{0\le j\le3}|Q_M(y_j)-Q_C(y_j)|
\ge\frac{v_M P_u p(p^2+\kappa_*p+\varepsilon_*)}{S_*}.
\]
When the static baseline admits an interior closed offset at gain \(v_C=v_M\), the infimum over physical finite spectra and allowed closed offsets is
\[
v_M P_u K_*\,\alpha+O(\alpha^{3/2})\qquad(\alpha\downarrow0)
\]
for fixed \(u,d,P_u,v_M,b_M\).

## Reduction to the two frequency endpoints

For \(0<\beta\le1\), the first increment of \(D(\beta y)\) at \(u\) is \(p_\beta=2\sin(\beta d/2)\sin(\beta a_0)>0\). The next two increments are \(p_\beta J_\beta\) and \(p_\beta K_\beta\), with
\[
J_\beta=\frac{\sin(\beta(a_0+d))}{\sin(\beta a_0)},\qquad
K_\beta=2\cos(\beta d)J_\beta-1 .
\]
For a candidate \(T=\Delta^3-\kappa\Delta^2+\varepsilon\Delta\) with \(\kappa,\varepsilon\ge0\), the sign after division by \(p_\beta\) is the sign of
\[
-2D(\beta d)J_\beta+\kappa(1-J_\beta)+\varepsilon .
\]
The limit \(\beta\downarrow0\) requires \(\varepsilon\le\kappa r\), and \(\beta=1\) requires \(\kappa(1-J)+\varepsilon\le q\). Since \(a_0\ge\pi/2\) and \(a_0+d<\pi\), we have \(0<J<1\). For fixed \(\varepsilon\), the smallest admissible \(\kappa\) is \(\varepsilon/r\), which minimizes the denominator \(8+4\kappa+2\varepsilon\) and relaxes the second constraint. Then \(\varepsilon\le\varepsilon_*\). The normalized linear-target slope \(\varepsilon d/(8+4\varepsilon/r+2\varepsilon)\) increases with \(\varepsilon\), so the endpoint conditions give the upper bound \(K_*\) in this contrast family.

To verify the entire frequency band at these coefficients, put \(a=a_0\), \(b=a_0+d\) and \(F(x)=\sin(ax)/\sin(bx)\) for \(0<x\le1\), with \(F(0)=a/b\). We show that \((F(x)-F(0))/x^2\) increases with \(x\). The Wronskian numerator of \(F'\) is
\[
W(x)=a\cos(ax)\sin(bx)-b\cos(bx)\sin(ax),\qquad
W'(x)=(b^2-a^2)\sin(ax)\sin(bx).
\]
As \(W(0)=0\), integration and a change of variables give
\[
\frac{F'(x)}x=(b^2-a^2)\int_0^1
\frac{\sin(axt)}{\sin(bx)}\frac{\sin(bxt)}{\sin(bx)}\,dt.
\]
Each factor is nonnegative and nondecreasing in \(x\). Indeed for any \(0\le k\le1\) the sine ratio \(\sin(kz)/\sin z\) increases on \(0<z<\pi\). Its derivative has numerator \(k\cos(kz)\sin z-\cos z\sin(kz)\), which vanishes at zero and has derivative \((1-k^2)\sin(kz)\sin z\ge0\). Apply this with \(z=bx\) and \(k=at/b\) or \(k=t\). Hence \(F'(x)/x\) increases. A second integration gives
\[
\frac{F(x)-F(0)}{x^2}=\int_0^1 t\frac{F'(xt)}{xt}\,dt ,
\]
so this quotient also increases. The quotient under the integral extends to zero by the sine expansions there.

The factor \(D(dx)/x^2\) decreases and is positive, since \(D(dx)=2\sin^2(dx/2)\) and \(\sin z/z\) decreases for \(0<z<\pi/2\). The latter follows by differentiating \(z\cos z-\sin z\), which starts at zero and decreases there. Thus
\[
\frac{(1+r)/J_\beta-1}{D(\beta d)}
=\frac{(b/a)[F(\beta)-F(0)]}{D(\beta d)}
\le\frac{(1+r)/J-1}{D(d)}.
\]
At \(\varepsilon_*=\kappa_*r\), this inequality gives \(\kappa_*(1+r-J_\beta)\le 2D(\beta d)J_\beta\), the required sign. It also holds at the zero frequency because that defect vanishes. For the full family of endpoint-feasible coefficients, the only remaining nonzero vertex of the feasible triangle is \((\kappa,\varepsilon)=(q/(1-J),0)\). Its sign follows because \((1/J_\beta-1)/D(\beta d)\) is increasing. This quotient is \(1/(1+r)\) times the difference between the displayed monotone quotient and \(r/D(\beta d)\), which decreases. The zero vertex gives a nonpositive third difference by the formula above, and convexity then gives the sign throughout the triangle. Nonnegative pair weights therefore give the closed-model bound after any nonnegative readout gain. Offsets cancel. For the exponential, its forward differences at \(u\) are \(P_u p,-P_u p^2,P_u p^3\), which gives the displayed directed lower bound.

## Exact affine approximation in the relaxed cone

Consider the real four-vectors obtained by adding a free constant to a conical combination of \(D(\beta y_j)\), \(0<\beta\le1\), and take the closure. This includes \(y_j^2\) by the limit \(2D(\beta y_j)/\beta^2\to y_j^2\). It also includes \(D(y_j)\). Both of these vectors have zero \(T_*\) contrast by the two endpoint equalities. For the quadratic vector, \(\Delta^3 y^2=0\), \(\Delta^2y^2=2d^2\), and \(\Delta y^2=2da_0\).

Let \(F_j\) be a target at the four times with \(T_*F>0\), and write \(E=T_*F/S_*\), \(R_0=F_1-F_0\), \(R_2=F_3-F_2\), and \(K_2=\sin(a_0+2d)/\sin a_0\). Let \(w\) and \(v\) denote the first increments of the quadratic and band-edge terms in a candidate, chosen by
\[
\begin{aligned}
w&=\frac{R_2-R_0+(1-K_2)(R_0-2E)}{2r+1-K_2},\\
v&=R_0-2E-w,\qquad
b_2=\frac{w}{2da_0},\qquad b_D=\frac{v}{2\sin(d/2)\sin a_0}.
\end{aligned}
\]
When \(w,v\ge0\), choose the constant \(b_0=F_0+E-b_2u^2-b_DD(u)\). The vector \(b_0+b_2y_j^2+b_DD(y_j)\) has residual \(+E\) at \(y_0\) and \(-E\) at \(y_1\), since its first increment is \(R_0-2E\). Its third increment is \(R_2-2E\) by the equation for \(w\). Its contrast vanishes, so the residual at \(y_2\) is forced to be \(+E\) and the residual at \(y_3\) to be \(-E\). Indeed the residual contrast is \(-T_*F=-S_*E\), and the dependence on the still-undetermined residual at \(y_2\), with the residual at \(y_3\) shifted by the same amount, has nonzero coefficient \(-2-\kappa_*\). Thus the relaxation achieves \(E\) exactly whenever the two fitted coefficients are nonnegative. For a finite-rate exponential this is a conditional statement about the relaxed cone.

For the linear target \(F_j=jd\), we have \(R_0=R_2=d\), \(E=K_*\), and \(0<K_2<1\), so
\[
w=\frac{(1-K_2)(d-2K_*)}{2r+1-K_2}>0,\qquad
v=\frac{2r(d-2K_*)}{2r+1-K_2}>0 .
\]
Here \(d>2K_*\) follows from \(S_*>2\varepsilon_*\). For the exponential, the target is the static baseline plus \(v_M P_u\alpha jd+O(\alpha^2)\), so continuity and positive linear weights ensure relaxed feasibility at sufficiently small positive \(\alpha\). At larger rates the nonnegative coefficients must be checked.

The linear relaxed optimum also bounds **any** affine-invariant linear certificate with coefficient absolute sum at most one and nonpositive sign on every defect. Such a functional is nonpositive on the relaxed cone and annihilates constants. Its value on the target is at most the maximum coordinate error of the constructed fit, namely \(K_*\). The normalized contrast \(T_*/S_*\) attains this value.

## Physical three-frequency approximation

Use \(b_0,b_2,b_D\) from the fit to \(F_j=jd\). Let \(\beta=\alpha^{1/4}\). Choose the three spectral frequencies \(-1,-1+2\beta,1\) with masses
\[
m_2=\frac{P_u\alpha b_2}{\beta^2},\qquad
m_D=\frac{P_u\alpha b_D}{2},\qquad
m_0=1-m_2-m_D ,
\]
where the mass \(m_0\) is at \(-1\). All masses are positive for sufficiently small positive \(\alpha\). Their probability loss is
\[
2m_0m_2D(\beta y)+2m_0m_DD(y)+2m_2m_DD((1-\beta)y).
\]
The first term is \(P_u\alpha b_2 y^2+O(\alpha^{3/2})\). The direct edge term is \(P_u\alpha b_D D(y)+O(\alpha^{3/2})\), and the remaining term is \(O(\alpha^{3/2})\). These bounds use \(m_2=O(\sqrt{\alpha})\), \(m_D=O(\alpha)\), and \(2D(\beta y)=\beta^2 y^2+O(\beta^4)\) at the fixed holds. With closed gain \(v_C=v_M\), take
\[
b_C=b_M+v_M(1-P_u)+v_M P_u\alpha b_0.
\]
The assumed interior margin \(0<b_M+v_M(1-P_u)<1-v_M\) keeps the shifted offset physical at sufficiently small \(\alpha\). The observed residuals are \(v_M P_u\alpha(+K_*,-K_*,+K_*,-K_*)+O(\alpha^{3/2})\). The directed lower bound has leading term \(v_M P_u K_*\alpha\) and remainder \(O(\alpha^2)\), proving the claimed first-order sharpness for physical spectra. This argument fixes the four holds as \(\alpha\) tends to zero.

## Calibration and replay

The same measurement and Markov-window conditions apply as in the preceding four-hold experiment. The common interior offset assumption concerns attainability by the fitted closed model. The directed lower bound only uses the signs and still applies if the closed offset range excludes the construction. For a fixed window, the sharper coefficient can be used in the randomized contrast test with \(S_*\), subject to the same calibrated lower bounds on \(P_u\), \(\alpha\) and the readout gain. [Four-hold measurement model](four-hold-survival.md#number-of-independent-measurements)

Run **`python3 ch39-sharp-four-hold.py`** from this directory. It checks the frequency-ratio monotonicity and contrast sign on grids, verifies the positive two-term fit and its finite-rate feasibility, and compares the explicit physical three-frequency error with the directed bound. The narrowest worked step is \(10^{-6}\), and the replay uses decimal trigonometry to resolve the small difference of competing terms. The final weak-rate physical errors converge to the directed lower bound. In the six replayed windows, the sharp slope is about 41.7 to 190.8 times the conservative slope. The worked parameters \((u,d)=(1.7,0.45)\) give \(K_*\approx0.00335935718\), about 51.9 times the conservative slope. These comparisons use the tested windows.
