# A complex time shift selects a unique weak radiation Galerkin limit

Use the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in its fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at a fixed nonzero real coupling. Along the expanding conformal-time path \(X=N_{\rm wave}^2t^2\), the first threshold occurs at \(t_c=\sqrt{X_1}/N_{\rm wave}>0\). The principal homogeneous quartic is negative definite before \(X_1\), has a double real projective zero at \(X_1\), and develops two real zero directions just above it. Its fixed-chart polynomial coefficients are real analytic near this positive critical time. [Actual quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Canonical curvature chart](https://github.com/the-omega-institute/trureturing-experiments/blob/dedef9f0f41040ac88bc062ab6ca4ca64b86a491/experiments/quantum-geometry/marked-radiation-coupled-formal/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2476)

We prove that the full sequence of real-time hard occupation-cutoff propagators has a unique joint weak operator limit on a sufficiently short closed time interval crossing the first threshold. The convergence is uniform for each fixed matrix element on the compact two-time square. The proof uses the positive elliptic energy derivative of the actual radiation family to construct a contractive analytic common time shift. The shifted forward equations have unique variational limits for strictly negative imaginary shift. An elementary integrated Cauchy-Riemann identity determines the real weak cluster functions from those unique shifted limits.

The resulting contraction family agrees with the known unique incoming unitary evolution through \(t_c\). Its backward family is its adjoint. We also prove the ordered composition identity for almost every intermediate time, using the strong boundary limits of the shifted analytic families. Norm preservation of the postcritical family and composition at every intermediate time remain open.

## Analytic reparameterization and positive form derivative

Let \({\cal H}=\ell^2(\mathbb N_0)\) in the fixed Hermite basis, \({\cal N}|n\rangle=n|n\rangle\), and \(W=1+{\cal N}\). The Hamiltonian \(H(t)\) on finite Hermite vectors has fixed finite occupation bandwidth at most four and entries bounded by \(C(n+1)^2\) in column \(n\), locally uniformly in time. The canonical curvature transformation and the actual polynomial trace-jet coefficients are analytic near \(t_c>0\), and all lower-degree normal-ordering corrections retain this regularity.

The previous energy-drift calculation establishes constants \(C>0,c_0>0,d_0\ge0\) such that
\[
 \partial_tH(t)-C H(t)\ \ge\ c_0 W^2-d_0\,1
\]
as a form on finite Hermite vectors on a sufficiently short interval containing \(t_c\). Recall the reason this bound includes both sides of the threshold. At \(t_c\) the homogeneous quartic \(P_{4,t_c}\le0\) has a double real zero direction, and \(\partial_tP_{4,t_c}\) is strictly positive there by the simple transverse crossing. For sufficiently large fixed \(C\), \(\partial_tP_{4,t_c}-C P_{4,t_c}\) is positive definite as a homogeneous quartic: the strict negative value of \(P_{4,t_c}\) away from its zero direction absorbs any negative time derivative there. Positivity persists on a neighborhood by continuity. The anti-Wick coherent-state inequality, allowing the bounded lower-degree polynomial terms, gives the displayed occupation form bound with the radial fourth moment \(4({\cal N}+1)({\cal N}+2)\). The argument is an open-neighborhood estimate in real time and includes a sufficiently small interval on both sides of \(t_c\). [Actual energy drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2471)

Introduce the analytic time coordinate
\[
 \tau(t)=\int_{t_c}^t e^{C(v-t_c)}\,dv,\qquad
 \frac{dt}{d\tau}=e^{-C(t-t_c)},\qquad \tau(t_c)=0 .
\]
The real map is strictly increasing. Its local analytic inverse extends to a complex neighborhood of the closed real interval after shrinking it if needed. Define on finite oscillator tests
\[
 A_0(\tau)=e^{-C(t(\tau)-t_c)}H(t(\tau)).
\]
By the chain rule,
\[
 A_0'(\tau)=e^{-2C(t(\tau)-t_c)}
                 \big(\partial_tH(t(\tau))-C H(t(\tau))\big).
\]
On a fixed compact interval strictly inside the real drift neighborhood this implies \(A_0'\ge c_1 W^2-d_1 1\) with \(c_1>0,d_1\ge0\). Set \(A(\tau)=A_0(\tau)+d_1\tau\,1\). Then
\[
 A'(\tau)\ge c_1 W^2.
\]
The scalar addition has a known effect on the real equation: on the retained finite space its propagator is that of \(A_0\) multiplied by \(\exp(-id_1(\tau_2^2-\tau_1^2)/2)\). Thus neither this multiplication nor the real time reparameterization changes uniqueness of the real weak cutoff limit.

Let \({\cal V}=D(W)\) with norm \(\|v\|_{\cal V}=\|Wv\|\), and let \({\cal V}^*\) be the Hilbert dual scale obtained by completion in the norm \(\|W^{-1}v\|\), with \({\cal H}\) as the central space. Pairings are induced by the Hilbert product, antilinear in the first argument. Fixed bandwidth and the quadratic occupation bound make every \(A(\tau)\) a bounded map \({\cal V}\to{\cal V}^*\). Its form matrix
\[
 B(z)=W^{-1}A(z)W^{-1}
\]
is a bounded norm-holomorphic operator on \({\cal H}\) for complex \(z\) in a sufficiently small neighborhood of the real interval. Indeed the matrix entries of \(A(z)\) are finite sums of analytic scalar coefficients multiplying fixed Wick monomial matrices. The latter become bounded operators after multiplication by \(W^{-1}\) on both sides, by the fixed bandwidth and occupation bound. All polynomial terms and the scalar addition have this property. Therefore scalar coefficient holomorphy implies norm holomorphy of \(B\). For real \(\tau\), \(B(\tau)\) is Hermitian and \(B'(\tau)\ge c_1 1\).

## Uniform dissipation in the lower complex time strip

Take a compact real interval \(J\) in the \(\tau\) coordinate, crossing zero, with some larger real neighborhood inside the drift and analytic region. By the Schwarz adjoint symmetry \(B(\overline z)=B(z)^*\), uniform complex Taylor estimates give
\[
 \operatorname{Im}B(x-i\delta)
   :=\frac{B(x-i\delta)-B(x-i\delta)^*}{2i}
      =-\delta B'(x)+O(\delta^3)
\]
in operator norm as \(\delta\downarrow0\), uniformly for \(x\) in this larger compact real neighborhood. The even Taylor terms cancel, and bounded third derivatives follow from norm holomorphy in a common complex neighborhood. Consequently for all sufficiently small positive \(\delta\),
\[
 \operatorname{Im}B(x-i\delta)\le -\tfrac12 c_1\delta\,1,\qquad
 \operatorname{Im} A(x-i\delta)\le -\tfrac12 c_1\delta W^2
\]
in form sense. The generator acquires strictly negative imaginary part at the lower horizontal shift.

Let \(P_K\) be the hard occupation projection onto \(0,\ldots,K\), and \(A_K(z)=P_KA(z)P_K\) on the retained space. For fixed real ordered times \(\sigma<\tau\) in \(J\) and complex shift \(z=x-i\delta\), choose \(x\) in a small real window and \(\delta>0\) small enough that every \(r+x\), \(\sigma\le r\le\tau\), lies in the real bound region. Define the shifted propagation by the finite ODE along the common horizontal translate
\[
 i\frac{d}{dr}u_K(r)=A_K(r+z)u_K(r),\qquad
             u_K(\sigma)=P_K\psi .
\]
This is integration over the same real time length \(\tau-\sigma\). Both time arguments of the analytic propagator are shifted by \(z\). For real \(z=x\) it is exactly the real finite propagator from \(\sigma+x\) to \(\tau+x\), with the scalar shift included. Extend the propagators by the identity on the omitted space when viewing them as bounded maps on the common Hilbert space.

At a strictly negative imaginary shift the finite solutions are contractive. With the Hilbert product antilinear first, the derivative of the squared norm is \(2\operatorname{Im}\langle u_K,A_K(r+z)u_K\rangle\), so
\[
 \|u_K(r)\|^2+c_1\delta\int_\sigma^r\|W u_K(v)\|^2\,dv
     \le \|P_K\psi\|^2 .
\]
The inequality survives the finite compression because \(P_K\) commutes with \(W\). In particular the entire zero-padded shifted propagator has norm at most one for each such common lower shift. The uniform bound also holds on the real shifts by unitarity there. The shifted finite propagators depend holomorphically on \(z\) by finite-dimensional analytic dependence of the ODE, or directly from the convergent finite-dimensional ordered integral series on compact parameter neighborhoods.

## Unique variational limit for every strictly lower shift

Fix \(z=x-i\delta\) as above, with \(\delta>0\). The finite energy inequality bounds the retained solutions uniformly in \(L^\infty([\sigma,\tau];{\cal H})\) and \(L^2([\sigma,\tau];{\cal V})\). Their derivatives are bounded in \(L^2([\sigma,\tau];{\cal V}^*)\), since \(A(r+z)\) is uniformly bounded between the two scale spaces and the projections \(P_K\) are contractions on both. Weak compactness in the Hilbert spaces of time-dependent scale vectors gives subsequential limits of the vectors and their derivatives in those spaces.

For every finite occupation test the corresponding scalar trajectory has derivative bounded in \(L^2\) in time, by the derivative bound paired with that test in \({\cal V}\). It is therefore uniformly Hölder continuous of exponent \(1/2\). Applying Arzelà-Ascoli to a countable dense set of finite tests and using the \(L^\infty{\cal H}\) bound identifies a weakly continuous \({\cal H}\)-valued representative \(u(r)\) of the variational limit, with uniform weak convergence of the selected trajectories on all fixed Hilbert tests. In particular \(u(\sigma)=\psi\). The weak \(L^2{\cal V}\) convergence and the finite-test equations give
\[
 i u'(r)=A(r+z)u(r)
                 \quad\text{in }{\cal V}^*\ \text{almost everywhere}.
\]
To justify passing to the equation, first use compactly supported smooth time tests paired with finite occupation vectors. For any fixed such occupation test the projected action stabilizes to its full finite action. Equivalently the bounded form pairing with \(A(r+z)\) passes to a weak \({\cal V}\) limit. A countable dense finite core then gives the \({\cal V}^*\)-valued distributional equality, hence the equation almost everywhere. The weak derivative belongs to \(L^2{\cal V}^*\).

The appropriate norm identity follows directly by finite projections on this Hilbert scale. For a weakly continuous Hilbert-space trajectory \(u\) with \(u\in L^2{\cal V}\) and \(u'\in L^2{\cal V}^*\), its finite coordinate projection \(P_Lu\) is an absolutely continuous finite-dimensional function with derivative \(P_Lu'\). Its norm obeys
\[
 \|P_Lu(r)\|^2-\|P_Lu(\sigma)\|^2
       =2\operatorname{Re}
               \int_\sigma^r\langle P_Lu(v),P_Lu'(v)\rangle\,dv .
\]
The projections commute with \(W\) and converge strongly on both scale spaces. Hence \(P_Lu\to u\) in \(L^2{\cal V}\), \(P_Lu'\to u'\) in \(L^2{\cal V}^*\), and their paired integrands converge in \(L^1\) by Cauchy-Schwarz. At each fixed endpoint the finite norm tends to the full Hilbert norm of the weakly continuous representative. Letting \(L\to\infty\) proves
\[
 \|u(r)\|^2-\|u(\sigma)\|^2
       =2\operatorname{Re}\int_\sigma^r
                         \langle u(v),u'(v)\rangle_{{\cal V},{\cal V}^*}dv .
\]
The continuous squared norm and weak continuity also imply strong Hilbert continuity of \(u\). In the variational equation this gives the exact dissipative energy identity
\[
 \|u(r)\|^2-\|\psi\|^2
       =2\int_\sigma^r
             \operatorname{Im}\langle u(v),A(v+z)u(v)\rangle_{{\cal V},{\cal V}^*}dv.
\]

Apply this identity to a difference of two such variational solutions. The imaginary form bound makes its norm nonincreasing. With zero initial difference it is identically zero. Therefore the variational solution at the complex shift is unique. Every finite-cutoff subsequence has a further subsequence with this same weak limit, so all fixed-time weak limits along the full cutoff sequence are unique.

In fact the shifted finite evolutions converge strongly on each input and at each fixed target time. Put \(D(r)=-\operatorname{Im}B(r+z)\), a bounded positive operator with uniform lower bound \(c_1\delta/2\). In the finite energy identity the integrated norm loss is \(2\int\langle W u_K,D(r)W u_K\rangle\,dr\). This is a weakly lower semicontinuous squared norm on \(L^2({\cal H})\), by bounded positive square root multiplication. The exact limiting energy identity therefore gives
\[
 \limsup_K\|u_K(r)\|^2
 \le \|\psi\|^2-2\int_\sigma^r\langle Wu(v),D(v)Wu(v)\rangle\,dv
 =\|u(r)\|^2 .
\]
Combined with weak convergence, this proves strong convergence at any fixed \(r\). The omitted fixed input tail tends to zero as \(K\to\infty\), making this strong convergence valid for the zero-padded propagators too.

The limiting shifted propagators satisfy the ordered two-time composition identity at each strictly lower common shift, by passing to the product of the finite propagators using strong convergence of their contractions. Their uniform bound is one.

## Elementary transfer of uniqueness to the real weak limit

The real finite propagators on \(J^2\) have joint weak operator subsequences that converge uniformly for each matrix element. This follows from the finite-test derivatives in both time arguments and their uniform bounds on fixed tests, together with joint scalar Arzelà-Ascoli and a diagonal argument. The limiting matrix elements are jointly continuous. These are precisely the earlier real weak Galerkin compactness properties. [Joint weak Galerkin framework](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

Fix an ordered interior pair of times \(\sigma<\tau\) of \(J\) and two Hilbert vectors \(\phi,\psi\). Take the small open real-shift interval \((-r_0,r_0)\) keeping the two endpoint translates and the interval between them inside the drift neighborhood. Write
\[
 f_K(z)=\langle\phi,U^A_K(\tau+z,\sigma+z)\psi\rangle
\]
for the zero-padded forward common-shift propagation defined above. This scalar is holomorphic on a complex neighborhood at finite \(K\), and
\[
 |f_K(x-i y)|\le \|\phi\|\|\psi\|\quad
             (x\in(-r_0,r_0),\ 0\le y\le \delta_0)
\]
on a sufficiently small lower rectangle. For each fixed point in its open lower portion, \(f_K\) has the unique limit supplied by the preceding variational argument. Only uniform boundedness near the boundary is needed for the following transfer.

For any smooth compactly supported time-shift test \(g\) in \((-r_0,r_0)\), the Cauchy-Riemann relation \(\partial_y f_K(x-i y)=-i\partial_x f_K(x-i y)\) gives
\[
 \int g(x)\big(f_K(x-i\delta)-f_K(x)\big)\,dx
       =i\int_0^\delta\int g'(x)f_K(x-i y)\,dx\,dy .
\]
The sign follows from one integration by parts in \(x\). Hence
\[
 \left|\int g(x)\big(f_K(x-i\delta)-f_K(x)\big)\,dx\right|
        \le \delta\|\phi\|\|\psi\|\|g'\|_{L^1}.
\]
This estimate is uniform in \(K\), including the real boundary. It uses the horizontal shifted evolution and does not require a complex vertical evolution segment.

Now choose any two real joint weak subsequential limits. They give continuous real-shift scalar functions \(f^{(1)}(x)\) and \(f^{(2)}(x)\) for the fixed pair and test vectors. For each fixed \(\delta>0\), the lower-shift integrals on the preceding estimate have the same limit along either subsequence, by pointwise complex-shift uniqueness and dominated convergence. The real integrals converge by the uniform real weak convergence. Taking the difference of the two estimates therefore gives
\[
 \left|\int g(x)\big(f^{(1)}(x)-f^{(2)}(x)\big)\,dx\right|
       \le 2\delta \|\phi\|\|\psi\|\|g'\|_{L^1}.
\]
Letting \(\delta\downarrow0\) makes the two real-shift functions equal as distributions, hence equal everywhere by their continuity. In particular the matrix elements of the two real weak limits agree at \(x=0\).

Every ordered interior pair and every two fixed tests can be treated this way. The diagonal value is the identity, the endpoints follow by joint weak continuity, and reverse ordered pairs follow by the adjoint symmetry of the real finite propagators. It follows that all real joint weak subsequential limit families coincide on the closed square \(J^2\). Since every finite-cutoff subsequence has a further uniformly weakly convergent subsequence on that square, the full sequence converges to this unique family \(V^A\), with uniform convergence for each fixed matrix element.

Undoing the real scalar phase and the monotone time reparameterization gives the same full-sequence uniqueness for the original radiation Galerkin propagators \(U_K(t,s)\) on a sufficiently short closed interval crossing \(t_c\). The exterior scalar-phase conventions make no difference, since the omitted projection tends strongly to zero. The limiting family \(V(t,s)\) is a contraction, jointly weakly continuous, with \(V(s,s)=1\), \(V(s,t)=V(t,s)^*\), and the weak forward and backward equations of the prior Galerkin result. The source-time strong continuity and finite-test backward derivative also carry over from that result.

Before the first threshold, the self-adjoint time-dependent dynamics on the common elliptic domain are unique and the finite Galerkin sequence converges strongly on compact strictly subcritical intervals. The earlier incoming unitary endpoint identifies the weak limit on the entire closed precritical interval through \(t_c\), by joint weak continuity. Thus the real limit obtained here agrees with that unitary evolution on the incoming region. If the initial precritical interval is extended farther back within its strictly elliptic regime, the exact finite cocycle and the strong precritical convergence give the same compatibility across this larger interval. [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/bec31f96de6c874623b41b9cb95a4b4a0ce62b81/experiments/quantum-geometry/radiation-unitary-endpoint/README.md)

## Ordered composition for almost every intermediate time

We give an additional consequence of the bounded analytic shift and its strong interior limits. Work in the reparameterized \(\tau\) coordinate, where \(V^A\) is the real limiting family. For any fixed ordered triple \(\sigma<r<\tau\) in the interior, consider the common-shift propagator limits on a lower rectangle as above. They obey the shifted composition identity at every strictly lower common shift by the strong variational convergence.

For each fixed Hilbert vector the corresponding analytic shifted limit is a bounded Hilbert-space-valued holomorphic function of its common shift. Indeed its finite approximants are uniformly bounded and holomorphic, and the convergence of scalar pairings throughout the lower rectangle implies weak holomorphy by the scalar normal-family principle. Local boundedness converts weak holomorphy into strong holomorphy, using the vector-valued Cauchy integral formula or its Taylor coefficients. This function has strong boundary values for almost every real shift in any smaller real interval. One justification is the local vector-valued Hardy argument. Restrict to a lower half-disk with a real diameter containing that smaller interval and use a conformal map from the disk. The bounded holomorphic Hilbert-space function on the disk has square-summable Taylor coefficients by Parseval applied to its concentric circles. They define an \(L^2\) boundary Hilbert-space function, whose Poisson integral recovers the holomorphic function. At Bochner Lebesgue points of this boundary function the Poisson approximate identity converges in Hilbert norm along nontangential approach regions. This follows by applying the usual Poisson kernel bounds to the scalar norm of the difference from the point value, splitting the integral into its shrinking local arcs and their complement. On interior subarcs the conformal map extends smoothly across the real straight boundary and preserves nontangential approaches. In particular vertical lower approaches give strong limits for almost every real shift.

The integrated Cauchy-Riemann estimate identifies the scalar pairings of these boundary values with the unique real weak limit. In detail, dominated convergence at almost every strong boundary point gives the same distributional boundary value, so the scalar real continuous matrix functions determined above equal these pairings almost everywhere. On a countable dense set of Hilbert vectors one may take a common set of full measure of real shifts. The uniform contraction bounds then extend strong boundary convergence to every vector for each shift in that set.

Apply this argument to the three pairs in the ordered triple. At almost every common real shift \(x\), the three shifted contractions tend strongly on every vector to their real limits as the common negative imaginary part tends to zero. The interior composition identity therefore passes to
\[
 V^A(\tau+x,r+x)V^A(r+x,\sigma+x)=V^A(\tau+x,\sigma+x)
\]
for almost every such \(x\). This yields ordered composition for almost every real triple of interior times. To see the measure conclusion, cover the ordered triple region by countably many local coordinate patches in which the two positive time differences and the common shift lie in product intervals and all triples remain inside the drift region. For every fixed pair of differences, the preceding argument gives the identity for almost every admissible common shift, by applying it locally at the triples of that slice. The matrix elements of the product of limiting operators are measurable, for instance by summing its Hilbert-basis pairings and taking the pointwise limit of the finite sums. A countable dense family of input and output tests decides the operator identity. Fubini's theorem in the two difference coordinates and the common shift then gives the almost-everywhere assertion for ordered triples.

For almost every fixed intermediate time \(r\), the identity holds for almost every pair of endpoints \(\sigma<r<\tau\). It extends to every such pair of endpoints for that intermediate time by separate continuity. Indeed for fixed \(r,\tau\), the scalar
\(\langle\phi,V^A(\tau,r)V^A(r,\sigma)\psi\rangle\) is continuous in \(\sigma\) by fixed-test weak continuity. For fixed \(r,\sigma\) it is continuous in \(\tau\) for the same reason. The right side has joint weak continuity. A Fubini argument first extends from almost every value of one endpoint to all of them, and then from almost every value of the other endpoint to all of them. Boundary or equal endpoint times are allowed by continuity and the identity on the diagonal.

We have therefore obtained the ordered composition law for a full-measure set of intermediate times, with arbitrary endpoints on its two sides. It gives the corresponding reversed ordered identity by adjoints. Undoing the analytic time change and scalar phase preserves these statements, since the real time change is a smooth increasing diffeomorphism and the scalar factors compose exactly.

The argument does not establish the ordered identity at a possibly exceptional intermediate time. When that middle time varies, both factors in the scalar product can have only weak continuity in their target time. Passing to products using weak continuity alone would require additional compactness. Consequently full ordered composition and norm preservation of the unique weak postcritical family remain separate questions.

The result identifies the weak limit of the actual hard occupation propagators on a crossing interval, using analytic dissipative evolution for a common lower time shift and the elementary real-boundary uniqueness estimate. It does not depend on choosing a frozen self-adjoint extension after the threshold or on assuming the conditional endpoint energy bound.

## Replay

Run `python3 ch39-radiation-complex-shift-uniqueness.py` with NumPy and SciPy. Optional arguments select the pinned frozen-resolvent and energy-drift source scripts. For wave number one and canonical quartic factor 1/2, the script analytically continues the Wick coefficients into the complex time coordinate, with $C=600$ and scalar derivative shift $10^7$. It verifies Schwarz adjoint symmetry and the positive normalized dissipation matrix at four real-time samples around the threshold, up to occupation cutoff 1024. It also evolves the vacuum horizontally across the first threshold at three negative imaginary shifts and cutoffs 32, 64 and 128. The squared-norm loss agrees with the integrated imaginary expectation within $10^{-8}$. The numerical contractivity tests concern finite sections. The analytic argument establishes the real weak-limit uniqueness and almost-everywhere composition.
