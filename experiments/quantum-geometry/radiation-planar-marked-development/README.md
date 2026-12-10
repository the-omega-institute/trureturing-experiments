# Local conformal development with conserved material current

The exact periodic planar radiation slice admits a local weak Einstein–Euler development in conformal coordinates with conserved material current, an entropy-dependent rest coefficient, and winding-one material labels. The initial rest coefficient is the one of the marked slice. The matter law throughout the development is \(p_{\rm f}=\rho/3\) together with the Stefan–Boltzmann relation between the rest energy density, the particle density and the specific entropy. The homogeneous volume clock is a separate gauge condition.

Use the bounded-variation initial data furnished by the periodic negative trace. In conformal orbit coordinates \((\tau,x)\) the metric is \(e^{2\alpha}(-d\tau^2+dx^2)+e^{2\beta}(e^{2\Gamma}dy^2+e^{-2\Gamma}dz^2)\). The same metric and signed stress data enter the development as in the barotropic conformal construction. The exact initial Eulerian velocity is \(-S w'/(6\ell)\), with the standing profiles and the exact trace in the original angle. At every fixed finite input the rest energy and baryon densities have positive lower bounds and the velocity has a strict subluminal margin. [Barotropic conformal data and derivative reconstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/2806) · [Signed Eulerian velocity](https://github.com/the-omega-institute/trureturing-experiments/pull/2799)

## The densitized conservation law

Here \(v\) is the signed fluid frame velocity, \(\gamma=(1-v^2)^{-1/2}\), \(U=e^{-\alpha}\gamma(\partial_\tau+v\partial_x)\), and \(G=\alpha+2\beta\). Write \(k=1/3\), \(p_{\rm f}=k\rho\), and
\[
  {\cal E}=(1+k)\rho\gamma^2-k\rho,\qquad
  {\cal J}=(1+k)\rho\gamma^2 v,\qquad
  {\cal P}=(1+k)\rho\gamma^2 v^2+k\rho.
\]
Use \(D=e^G n\gamma\) for the densitized time component of the material current. The coordinate conservation law is
\[
                         \partial_\tau D+\partial_x(vD)=0 .
\]
The metric variables and the first two fluid equations are those of the barotropic conformal system. The additional conserved \(D\) does not change their source or the metric constraints, because the stress law in \((\rho,v)\) is unchanged. On a homogeneous step in the fractional splitting, \(({\cal E},{\cal J},D)\) obeys exactly the flat radiation system with effective rest particle density \(\widehat n=D/\gamma\). Its logarithmic rest coefficient is
\[
          \widehat\Sigma=\log\rho-\tfrac43\log(D/\gamma),\qquad
          \Sigma=\log(\rho/n^{4/3})=\widehat\Sigma+\tfrac43 G .
\]
The homogeneous Riemann solver uses the two radiation acoustic waves and the contact at fluid speed. The contact can change particle density and entropy while leaving the stress variables fixed. In a source step, \(D\) is held fixed. The acoustic and metric source equations then depend on \(\rho,v\) and the metric variables, with no dependence on the absolute level of \(\widehat\Sigma\). [Conformal balance laws, Eqs. (3.18)–(3.19)](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content) · [Flat radiation with entropy and particle number](https://www.math.ucdavis.edu/~temple/WissmanCMP.pdf)

## Variation under the metric source

Here are the additional estimates needed when the flat material-current solver is used in the periodic conformal Glimm construction. Put \(q=\log\rho\), \(y_0=\operatorname{arctanh}v\), \(a_0=\sqrt k/(1+k)\), and \(F(s)=\operatorname{arsinh}(2a_0\sinh(s/2))\). On the acoustic wave curves a jump \(s\) in \(q\) produces a jump in \(y_0\) of
\[
 \begin{array}{ll}
 F_1(s)=-a_0s\quad(s\le0),&F_1(s)=-F(s)\quad(s\ge0),\\
 F_3(s)= F(s)\quad(s\le0),&F_3(s)= a_0s\quad(s\ge0).
 \end{array}
\]
The first wave is a shock when \(s\ge0\). The last wave is a shock when \(s\le0\). The two jumps \(s_1,s_3\) obey \(s_1+s_3=\Delta q\) and \(F_1(s_1)+F_3(s_3)=\Delta y_0\). Since \(F'(s)\ge a_0>0\), solving the scalar equation for \(s_1\) has a uniformly positive inverse slope in modulus. The wave strengths are Lipschitz functions of the pair differences \((\Delta q,\Delta y_0)\); their dependence has no base-point level. The formulas follow also by differentiating the rarefaction invariants \(y_0\pm a_0 q\) and using the acoustic shock Hugoniot relation. The strengths of shocks in the \(y_0\pm a_0q\) variables are accordingly Lipschitz functions of those same pair differences.

For a shock put \(r=e^s\). The flat material current and stress Rankine–Hugoniot relations give the signed logarithmic coefficient change
\[
 g(s)=s-\frac{1+k}{2}\log\frac{r(r+k)}{1+kr}.
\]
In fact the squared particle density ratio across the shock is \(r(r+k)/(1+kr)\). The function \(g\) is smooth and odd, with \(g'(0)=0\), and it is strictly increasing away from zero. This follows by differentiating, which gives
\[
 g'(s)=\frac{k(1-k)(r-1)^2}{2(r+k)(1+kr)}.
\]
There is zero coefficient jump along each rarefaction. Consequently the signed contact strength is \(\Delta\widehat\Sigma\) minus the sum of the signed shock coefficient jumps. The shock increments have the orientation signs used by the entropy interaction inequality. The actual principal invariant strength of a shock of log compression \(s\ge0\) is \(\omega=a_0s+F(s)\). The required convexity of \(g(s(\omega))\) holds with this strength. In fact, writing \(z=\sinh(s/2)>0\) and \(b=2a_0\), one has
\[
 \frac{g'(s)}{\omega'(s)}
   =\frac{1-k}{2a_0}
   \left(1+\frac1{b^2 z^2}
     +b^{-1}\sqrt{\left(1+\frac1{b^2 z^2}\right)\left(1+\frac1{z^2}\right)}\right)^{-1}.
\]
Every nonconstant term in the denominator decreases. This verifies the convexity premise in the interaction estimate with the exact invariant strength at finite jumps.

Use the acoustic and entropy variation functionals of the flat radiation Glimm solver on a fixed compact acoustic range. The entropy functional has positive contact cost and subtracts a fixed small positive multiple of the entropy change magnitudes from the acoustic shock strengths. These are the signs in the increment and variation estimates of Propositions 4, 7 and 8 in the cited source. The functional controls total variation in \((q,y_0,\widehat\Sigma)\), including rarefactions by the auxiliary acoustic functional and the initial variation term. Each of its pair costs is a Lipschitz function of the pair differences by the formulas above. The interaction estimates bound its homogeneous update without any bound on the absolute coefficient level. The constants depend on the compact acoustic range and the initial total variation. [Wissman, Sections 2.3, 2.4 and 3](https://www.math.ucdavis.edu/~temple/WissmanCMP.pdf)

To include the conformal sources, use the same staggered short homogeneous slabs and source kicks on each periodic mesh. On a fixed compact acoustic and metric range, the source update of the first-order state \((q,y_0,\widehat\Sigma,W)\) is \(Z\mapsto Z+\Delta\tau R_{\Delta\tau}(Z)\). The functions \(R_{\Delta\tau}\) have uniformly bounded first derivatives there. Their increment and derivative bounds are independent of the absolute level of \(\widehat\Sigma\), since the acoustic and metric updates ignore that level, \(D\) is fixed, and the mark update is additive. Across any two states, the difference of the two source increments is bounded by \(C\Delta\tau |Z_R-Z_L|\). The translation independence and Lipschitz bounds for the pair costs then bound their changes by this same quantity. This holds for the whole finite-strength wave at each mesh edge.

For a cyclic list of states define the directed variation as the sum of the pair costs of consecutive states, including the seam. On a homogeneous slab with noninteracting Riemann fans the cost across a subdivided fan equals the cost across its endpoints. A rarefaction has zero shock and contact cost, a shock contributes its single signed increment in the prescribed cost, and the contact contributes its absolute strength. The interaction estimates of Propositions 3 and 4 give the triangle inequality for this directed cost. They also ensure that discarding a portion of the list by ordered sampling can only decrease its variation. Applying the source map to the whole pre-reset profile increases its directed variation by at most a constant times Δτ times the ordinary total variation. These estimates give a row inequality \(\mathcal L_{j+1}\le(1+C\Delta\tau)\mathcal L_j\) for the sum of acoustic and entropy costs and the ordinary variation in the linear metric wave coordinates. Ordinary variation is bounded by this sum on cyclic rows, as shown below. The discrete Gronwall bound is uniform over sufficiently short time.

Orient the metric wave variables so that all speeds in the first-order homogeneous system are \(0,\pm1\) or the three fluid speeds. Their source is algebraic in the seven metric variables \(W=(e^{2\alpha},\alpha_\tau,\alpha_x,\beta_\tau,\beta_x,\Gamma_\tau,\Gamma_x)\) and the two acoustic variables. On one period the signed jumps of either Riemann invariant sum to zero. The rarefaction strengths in each invariant are therefore bounded in sum by the shock contributions to it, which in turn are bounded by the principal shock strengths. Along staggered mesh curves the same telescoping applies to the cyclic list of states. A small fixed entropy weight in the interaction functional keeps each shock cost at least half its principal strength in the fixed compact acoustic range. This gives the stated variation control on periodic rows and at intermediate fan times.

The acoustic values themselves can be controlled on these rows. Put \(B_\pm={\cal E}\pm{\cal J}=\rho(1\pm k v)/(1\mp v)>0\). The homogeneous system preserves both coordinate integrals. The source satisfies \(|T_1\pm T_2|\le C B_\pm\) when the metric first derivatives are bounded. For example
\[
 T_1\pm T_2
 =-(\alpha_\tau\pm\alpha_x)({\cal E}+{\cal P}\pm2{\cal J})
 -2\beta_\tau(B_\pm+p_{\rm f})
 \mp2\beta_x({\cal P}\pm{\cal J}-p_{\rm f}).
\]
Each bracket has absolute value bounded by a constant times \(B_\pm\), by the normalized radiation formulas. Also \(\log B_\pm\) has bounded variation controlled by the acoustic functional because its derivatives in \(q,y_0\) are bounded. For each of \(B_+,B_-,D\), the following mean and variation argument bounds its level. [Conformal Glimm source and periodic application](https://github.com/the-omega-institute/trureturing-experiments/pull/2806)

In detail, if \(J>0\) has log variation \(V_*\) on a row of length \(2\pi\), then
\[
 \operatorname{TV}(J)\le V_*\sup J
              \le V_* e^{V_*}(2\pi)^{-1}\int_0^{2\pi}J\,dx.
\]
Thus the reset error in its integral is at most a relative \(C\Delta x\), since each new value samples within its own cell. For \(B_\pm\) the source integral changes by at most a relative \(C\Delta\tau\); for \(D\) the source keeps it fixed. Both types of step preserve positivity. Over a fixed short time, the products of \(1\pm C\Delta x\) and \(1\pm C\Delta\tau\) bound the three means above and below by positive constants. Combining each mean with the log variation bounds gives pointwise level bounds. The ratio \(B_+/B_-\) is strictly increasing in \(v\) with range \((0,\infty)\); the acoustic velocity and density stay in a fixed compact physical subdomain. The compact range and the estimates can be obtained by a simultaneous bootstrap. Use the acoustic functional first, whose homogeneous bound is independent of the mark and whose finite-compact source bound permits a Gronwall bound with fixed slack above the initial wave sum. Bound \(\log B_\pm\) by that acoustic bound and the source-free means up to factors close to one for short time. This gives a compact acoustic range with slack independent of the entropy weight. On it fix the entropy functional and its source constants. The metric sup norm starts bounded and changes by bounded homogeneous constant-speed transport and \(O(\Delta\tau)\) source increments in its wave coordinates. Choose the time small enough that the above inequalities stay within the selected acoustic and metric bounds. The mark-level estimate then gives finite lower and upper bounds for \(D\) without a mark-level bootstrap.

The resulting BV bounds give compactness of the first-order variables. The time translation bound follows from the bounded wave speeds and uniform spatial variation, with \(O(\Delta x)\) allowed for intervals containing just one reset. The smooth source increments contribute at most a constant times the time lag. A subsequence therefore converges strongly in local \(L^1\), including its initial trace. Every fluid and metric first-order flux and algebraic source then converges locally in \(L^1\). The additional entropy inequality will be taken on the same subsequence.

## Reconstruction of the metric and constraints

Use first derivatives \(A=\alpha_\tau,B=\alpha_x,P=\beta_\tau,Q=\beta_x,R=\Gamma_\tau,L=\Gamma_x\) as independent variables at the approximation stage. Their homogeneous wave variables have speeds \(\pm1\). The exact waves satisfy
\[
 \begin{aligned}
 A_\tau-B_x &= P^2-Q^2-R^2+L^2-\tfrac{2\kappa}{3}e^{2\alpha}\rho,&
                         B_\tau-A_x&=0,\\
 P_\tau-Q_x &=-2P^2+2Q^2+\tfrac{\kappa}{3}e^{2\alpha}\rho,&
                         Q_\tau-P_x&=0,\\
 R_\tau-L_x &=-2PR+2QL,& L_\tau-R_x&=0 .
 \end{aligned}                                                       \tag{1}
\]
The equation for \(e^{2\alpha}\) is \(\partial_\tau e^{2\alpha}=2 A e^{2\alpha}\). These are the conformal equations (3.14)–(3.16) expressed directly in first derivatives. All sources are algebraic. Integrate \(A,P,R\) in \(\tau\) from the three supplied initial metric potentials. The three curl equations and the initial derivatives identify their spatial derivatives with \(B,Q,L\) in distributions. Positivity of the evolved \(e^{2\alpha}\) and its scalar time equation identify it with the corresponding reconstructed power of the potential. The reconstructed metric is locally uniformly nondegenerate and Lipschitz. [Conformal wave equations](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content)

For the constraints put \(J=e^{2\beta}\) and \(E=e^{2\alpha}\). The two divergences can be read as distributions by writing
\[
 \begin{aligned}
 H&=J(2AP+2BQ+P^2+Q^2-R^2-L^2-\kappa E{\cal E})-2\partial_x(JQ),\\
 M&=J(-2AQ-2BP-2PQ+2RL-\kappa E{\cal J})+2\partial_x(JP).
 \end{aligned}
\]
For smooth solutions they obey \(H_\tau+M_x=0\) and \(M_\tau+H_x=0\). These identities also hold for the constructed limit. To see this, mollify the three metric potentials and the stress components \({\cal E},{\cal J},{\cal P},p_{\rm f}\) locally in time and periodically in space. Use the differentiated mollified potentials so the curl identities hold exactly. Let \(e_\alpha,e_\beta,e_\Gamma\) be the residuals in the three wave equations, written in stress components as in (3.14)–(3.16), and \(e_1,e_2\) the residuals in the two stress balance laws. In particular \({\cal P}\) is mollified as a whole before inserting its derivative. The residuals are bounded and tend to zero in \(L^1_{\rm loc}\), since derivatives commute with mollification and all source terms are algebraic on a bounded range. In the smooth regularized system, substituting the actual wave and stress derivatives into the constraint divergence gives
\[
 \begin{aligned}
 H_\tau+M_x&=J(2P e_\alpha+2(A+P)e_\beta-2R e_\Gamma-\kappa E e_1),\\
 M_\tau+H_x&=J(-2Q e_\alpha+2(Q-B)e_\beta+2L e_\Gamma
                                      +2\partial_x e_\beta-\kappa E e_2).
 \end{aligned}
\]
All quantities here are the regularized ones. The derivative residual in the second line tends to zero in distributions by integration against \(J\) times a smooth test, whose first spatial derivative stays bounded. All other errors converge to zero locally in \(L^1\). In the divergence definitions the derivative terms are whole derivatives of strongly convergent products. Therefore the weighted constraints satisfy the homogeneous two transport equations in the limit.

The initial trace of these distributions follows from \(L^1\) continuity of the acoustic and first metric variables and the continuity of the metric potentials. It vanishes by the initial marked ADM constraints. Solving the constant-speed equations for \(H+M\) and \(H-M\) on the circle gives zero at every time. The three wave relations and two constraints are independent linear combinations of the five plane-symmetric Einstein equations, so the distributional equations all hold. At this regularity the curvature can be computed by \(\partial\Gamma+\Gamma\Gamma\) with bounded connection coefficients. Multiplication of a derivative term by a Lipschitz coefficient is interpreted by the product rule as a whole derivative and an integrable product. This prescription is the distributional limit of the mollified positive metrics, which have strong local \(L^p\) convergence of each first derivative for finite \(p\). [Conformal constraints and propagation, Eqs. (3.20)–(3.22)](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content) · [Distributional curvature](https://ems.press/journals/pm/articles/1687)

## Physical entropy and material labels

The Stefan–Boltzmann specific entropy is a fixed positive constant times \(e^{3\Sigma/4}\). Define \(\widehat{\cal S}=D e^{3\widehat\Sigma/4}\) as its effective coordinate density without the factor \(e^G\). Each homogeneous Riemann solution conserves the \(D\) current and satisfies \(\partial_\tau\widehat{\cal S}+\partial_x(v\widehat{\cal S})\ge0\). Across a contact the \(D\)-flux relative to the contact vanishes. Across a shock that relative flux is the same on both sides and the specific entropy increases in the direction of material flow, as is seen from \(g(s)\) and the compressive Lax orientation. Thus the product of relative flux and the entropy jump is nonnegative. The centered rarefactions solve the smooth equations and give no defect.

For a conformal source step at fixed \(D\), write \(T_1,T_2\) for the sources in the \({\cal E},{\cal J}\) equations. The identity
\[
 \frac{d{\cal E}-v\,d{\cal J}}{\rho}=d\log\rho+(1+k)d\log\gamma
\]
gives
\[
  \partial_\tau\widehat\Sigma\big|_{\rm source}
   =\frac{T_1-vT_2}{\rho}
   =-\frac43(G_\tau+vG_x).
\]
For the second equality one can contract the conformal stress equations with the fluid velocity, using the flat acoustic flux for the homogeneous part. In the full smooth energy equation, \(U(\rho)+(\rho+p_{\rm f})\nabla_\mu U^\mu=0\), the volume term in the divergence equals \(e^{-\alpha}\gamma(G_\tau+vG_x)\). This identifies the part missing in the flat step. Consequently the source update of \(\widehat{\cal S}\) has balance \(-\widehat{\cal S}(G_\tau+vG_x)\).

For completeness the random row resets can be handled in this additional weak balance by the same consistency argument as for conservation. Choose the row offsets independently and uniformly over a staggered cell. At each reset and for a fixed smooth test, freeze the test at each cell center. The difference between the sampled and averaged entropy density in the cell has conditional mean zero given the previous rows. Summing with the center tests gives a martingale increment bounded in absolute value by \(C\Delta x\) times the uniform spatial variation of the entropy density, with a fixed test norm. The variance of the sum of these increments up to a fixed time is \(O(\Delta x)\) at fixed Courant ratio. Replacing the frozen tests by the original tests costs \(O(\Delta x^2)\) per row by the spatial Lipschitz bound on the test and the variation bound. The same estimates hold for \(D\). Along dyadic meshes a probability-one set makes both reset errors vanish for a countable dense set of smooth tests. The Glimm consistency for the other equations and strong compactness are taken on that set. Each source jump is \(\Delta\tau\) times its chain-rule derivative at the pre-row state plus \(O((\Delta\tau)^2)\) uniformly on the compact range. The bounded-speed BV time modulus controls replacing this pre-row state by the states throughout its homogeneous slab, at \(O((\Delta\tau)^2)\) per slab in the integrated source term. The split source contributions therefore converge to the displayed algebraic sources by strong \(L^1\) convergence of their arguments. The homogeneous entropy inequality and its source contributions therefore give
\[
  \partial_\tau\widehat{\cal S}+\partial_x(v\widehat{\cal S})
             \ge -(G_\tau+vG_x)\widehat{\cal S}
\]
as distributions. The metric is Lipschitz and the coefficient and flux are bounded. Multiplication by \(e^G\), justified using smooth approximations of the Lipschitz factor and its first derivatives, cancels exactly this source. The physical entropy satisfies
\[
                        \partial_\tau(e^G\widehat{\cal S})
                         +\partial_x(v e^G\widehat{\cal S})\ge0.
\]
This is the covariant entropy production law for the Stefan–Boltzmann radiation law. The material current itself has equality.

Use the initial angular coordinate with period \(2\pi\) in both the conformal line and the material labels. On the periodic lift the one-form \(D\,dx-vD\,d\tau\) is distributionally closed by current conservation. It has a locally Lipschitz potential divided by \(D_0\), chosen to equal the initial longitudinal label \(x\). The potential increases by \(2\pi\) under the deck translation since the conserved mass is \(2\pi D_0\) in the corresponding coordinate units. Its spatial derivative is bounded above and below away from zero. Together with the unchanged transverse labels this gives the winding-one material chart and the identity \(U(Z^A)=0\) almost everywhere. Returning to the prescribed homogeneous spatial volume clock is an additional gauge problem, especially at an initial reflection corner where the original lapse vanishes.

The entropy inequality also has a direct material interpretation. Test it with smooth functions of time and the longitudinal label by composing with the Lipschitz label map and using bounded-current approximation. The material advection identity cancels the spatial test derivative and \(D\,dx=D_0\,dZ^1\). It follows that the specific entropy, expressed in the material chart, has nonnegative time derivative in distributions and therefore a nondecreasing representative along almost every material label.

## Replay

The standard-library replay pins the barotropic conformal analysis. It checks the fluid source and entropy identity, the exact residual equations for both constraints, and the finite-shock material-current relation. The local existence argument uses the periodic variation and consistency estimates above.

~~~sh
python ch39-radiation-planar-marked-development.py
~~~
