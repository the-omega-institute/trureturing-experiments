# A Ward tide from colliding free scalar waves

This model generates the coefficient of the [local Ward curvature interaction](ward-curvature-coupling.md) with finite-energy matter fields. Use flat spacetime with light speed one at zeroth order and retain the first metric response in (G). The curvature coupling strength (lambda) is a parameter of the action.

## Prepared wave fields and common stress

Choose nonnegative profiles (f,g) supported in ([2,3]) and ([6,7]), respectively. Both are positive on a neighborhood of their support midpoints. For either profile (j), the regular radial wave is
[
Phi_j(t,r)=rac{j(t-r)-j(t+r)}r.
]
Its origin value is (-2j'(t)), as follows from the equivalent spherical average (-rac1{2pi}int_{S^2}j'(t+mathbf ncdotmathbf x),dOmega). Each plane-wave profile solves the massless wave equation, so the average does too. For smooth compact profiles all these solutions are smooth. The replay uses compact profiles with eight continuous derivatives. Writing (v=rPhi_j) gives (r^2[(partial_tPhi_j)^2+(partial_rPhi_j)^2]=v_t^2+v_r^2-partial_r(v^2/r)). Both boundary terms vanish. The energy on each time slice is (4piint |j'(s)|^2,ds). [Spherical waves and finite propagation](https://www.math.toronto.edu/ivrii/PDE-textbook/Chapter9/S9.1.html)

Put (p=t-r, q=t+r). Since (ple q) and the supports are ordered, the product
[
W=Phi_fPhi_g=-f(p)g(q)/r^2
]
has support in (pin[2,3],qin[6,7]). The collision lies at (4le tle5), (3/2le rle5/2), within the future cone of the origin.

For each of the two apparatus channels, prepare an independent pair of massless fields
[
(arphi_i,chi_i)=(m_i,sqrt{1-m_i^2})Phi_f,qquad -1le m_ile1 .
]
Only (arphi_iPhi_g=m_i W) enters the curvature coupling. The minimally coupled stress of the pair equals the stress of one copy of (Phi_f) pointwise, since the kinetic stress is quadratic and the squares of the two coefficients sum to one. This holds across arbitrary prepared amplitudes, including the two magnitudes in the [common-record calibration](paired-tidal-polarizations.md#error-linked-to-the-record).

Use four further massless scalars (T,X^1,X^2,X^3) as clocks and spatial axes. On an initial ball of radius greater than (7), take the Cauchy data of (T=t), (X^i=x_i), then truncate the data smoothly outside a larger ball. Throughout the collision (t+rle7), so finite propagation gives exactly these gradients there. The four kinetic tensors in that region sum to (operatorname{diag}(2,0,0,0)). For sufficiently small (|lambda|) the collision stress has operator norm less than (2), and adding it to that tensor preserves the dominant energy inequality. The other free kinetic tensors also obey the inequality.

For the local covariant action, let (U=-
abla T), let (N) be the gradient of the appropriate linear combination of the spatial scalars, and let (L=(-U^2)N+U(Ucdot N)). Set (mathcal E^{abc}=epsilon^{dabc}
abla_d T), with the orientation giving the spatial Levi-Civita tensor on the collision. For each channel use (A^a=mathcal E^{abc}
abla_b(arphi_iPhi_g)L_c), (Q=Lotimes A+Aotimes L), and interaction (-lambdaintsqrt{-g},mathcal E^{iab}mathcal E^{jcd}Q_{ij}R_{abcd}/4). These expressions are regular on the truncated frame. The interaction has zero scalar-field variation on the exactly flat background because its curvature vanishes. Its flat metric variation is the Ward stress of the previous experiment. Choose the two directions related by the same active (-pi/4) rotation about the detector axis. This gives a pair of sourced stresses with amplitudes (m_1,m_2), identical flat (T^{0mu}) across prepared branches and identical stress trace. [Flat metric variation and frame rotation](ward-curvature-coupling.md) · [Paired polarization convention](paired-tidal-polarizations.md)

## Exterior tide at finite radius

For a unit source coefficient define (F(u)=int W(u+y_1,|mathbf y|),d^3y). At the observer (R e_1) let (u=t-R). For (R>5/2), spherical angular integration in the exact retarded kernel changes the distance variable from (R-r) to (R+r). It gives
[
Rintrac{W(t-|R e_1-mathbf y|,|mathbf y|)}{|R e_1-mathbf y|},d^3y
= 2piint_0^infty r,drint_{u-r}^{u+r}W(	au,r),d	au
=F(u).
]
Equivalently (F(u)=-2piiint_{ple ule q}f(p)g(q)/(q-p),dp,dq). The response is exactly radial before applying the Ward differential operators. For a radial function (P(R)), (partial_1(partial_1^2+partial_2^2)P=P'''+P''/R-P'/R^2) on the positive first axis. Apply this to (P(R)=F(t-R)/R) and take the two time derivatives in (R_{0203}). The one-channel background-subtracted tide per unit coefficient, in the normalization (R R_{0203}/(2Glambda)), is
[
F^{(5)}(u)+2F^{(4)}(u)/R+3F^{(3)}(u)/R^2+3F''(u)/R^3.
]
The rotated source gives the same scalar gain in the other detector channel. The formula holds at each exterior radius. [Retarded linearized metric and curvature](https://web.mit.edu/sahughes/www/8.962/index.html) · [Axial rotation and curvature](paired-tidal-polarizations.md#exact-finite-distance-transfer-and-causal-launch)

At a positive plateau of (f), all the terms have negative sign. At a positive plateau of (g), the kernel after factoring out (2pi g(u)) is (3(2-x)(x^2+4)/(u-p)^5) with (x=(u-p)/R). The overlap geometry implies (0<x<2), so the late tide is positive. Between the supports, (F) is constant and negative and the tide is exactly zero. Before the first support and after the second, (F) is zero. The replay gives rational enclosures at both plateaus and compares the original distance integral with the double-null integral at three radii.

## Preparation and leading-order scope

The free fields use branch-conditioned Cauchy data. Their incoming amplitudes may already encode a locally co-prepared record. A local intervention on identical pasts needs a source. For example, switch the outgoing packet on with (eta(t)) increasing smoothly from zero to one in (7/4<t<2). The drive (Box(etaPhi_f)) is confined during the switch to (rle3-t<t), within the future cone of a record at the origin. It switches off before the collision and then leaves the same outgoing packet. The controller stress and a microscopic measurement-to-preparation interaction remain open. The flat free fields give the source of the leading retarded metric at order (Glambda). A solution of the coupled nonlinear equations would also have to include corrections to the field profiles, clock, frame and their stress.

Run `python3 ch39-radial-scalar-ward-packet.py` in this directory. The compact plateau has mass (3/4) in either null coordinate. The tide certificate multiplies exact rational masses on a partition by monotone endpoint bounds for the derivative kernel. The distance integral is an independent numerical control for the finite-radius transfer.
