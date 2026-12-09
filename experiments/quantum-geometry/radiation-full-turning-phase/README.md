# Strong-resolvent limits at the first standing-wave radiation threshold

Consider the one-standing-mode, inversion-even, zero-circulation marked ADM radiation quartic on the flat coordinate \(2\pi\)-torus. Use the positive linear scalar oscillator, the pure degree-four Wick ordering and a fixed nonzero real quartic coupling. The frozen Hamiltonian includes the positive conformal Hamiltonian normalization and the linear canonical oscillator transformation at the chosen volume reading. We assume the canonical chart and these coefficients vary smoothly near the first critical value, with the free frequency and the quartic normalization strictly positive.

Put \(X=(N/(ah))^2\), where \(N\) is the spatial wave number, \(a\) the scale factor and \(h>0\) its proper-time expansion. The first critical background is \(X_1\simeq0.109821497\). For \(X<X_1\) the quartic is negative definite and the minimal Hamiltonian is essentially self-adjoint. At \(X_1\) the principal symbol has one double real projective direction, a nonreal complementary pair and negative second transverse coefficient. Its minimal operator has deficiency indices \((2,2)\). We use the exact simple-discriminant-root and transverse-sign results, including the critical asymptotic solutions, established in the earlier studies. [Open-interval classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md)

The unique subcritical self-adjoint operators have multiple strong-resolvent subsequential limits as \(X\uparrow X_1\). Their cluster set consists precisely of the separated critical self-adjoint extensions with reflection-related boundary lines at the two ends of the configuration axis. Every isotropic line in the right-end oscillatory boundary space occurs. Thus continuity of the frozen coefficients and essential self-adjointness before the threshold fail to determine a unique critical domain. The claim concerns this autonomous family of fourth-degree Hamiltonians.

## Normal form

Represent the oscillator on \(L^2(\mathbb R,dq)\), with \(D=-i\partial_q\). A smoothly varying quadrature rotation places the stationary angular direction continuing the double root at \((q,\xi)=(1,0)\). The implicit function theorem applies because the transverse second derivative is strictly negative. The quartic value at this stationary point crosses zero transversely. Indeed the discriminant has a simple zero, and the only vanishing factor in its local root product is the squared difference of the two merging roots. Equivalently the discriminant locus near this ordinary double root is the hypersurface on which the local stationary value is zero. A nonzero second derivative makes that value a smooth transverse defining function. This can also be seen by factoring the polynomial into its local merging quadratic and its nonvanishing complementary quadratic.

Use the negative of the stationary value as parameter \(\epsilon>0\) on the subcritical side, so \(\epsilon\asymp X_1-X\). The real Weyl symbol of the Hamiltonian is
\[
 P_{4,\epsilon}+P_{2,\epsilon}+g_\epsilon,\qquad
 P_{4,\epsilon}=-\epsilon q^4+a_\epsilon q^2\xi^2+b_\epsilon q\xi^3+c_\epsilon\xi^4,
 \qquad P_{2,\epsilon}=d_\epsilon q^2+e_\epsilon q\xi+f_\epsilon\xi^2.
\]
Here \(a_\epsilon,\ldots,g_\epsilon\) denote symbol coefficients, all smooth to zero parameter. At zero \(a_0<0,c_0<0,b_0^2-4a_0c_0<0\), with these strict signs persisting nearby. The pure Wick-to-Weyl quartic correction in degree two is \(-\Delta P_4/4\). The rotation preserves this correction and the positive free symbol \(\omega_0(q^2+\xi^2)/2\), so
\[
 d_0=(\omega_0-a_0)/2>0,\qquad \eta=\sqrt{-d_0/a_0}>0.
\]
The coefficient of the fourth derivative stays nonzero. All Hamiltonians commute with reflection \(q\mapsto-q\).

The finite Hermite span and \(C_c^\infty(\mathbb R)\) have the same minimal graph closure, since each is dense in Schwartz space in its Schwartz topology and polynomial differential expressions act continuously from Schwartz space to \(L^2\). The local quadrature rotation is implemented by metaplectic unitaries converging strongly, as do their adjoints. Conjugating a strongly convergent sequence of resolvents by these unitaries preserves strong convergence by the uniform nonreal resolvent bound. All analysis below therefore takes place in the rotated chart.

## Exact uniform slow and fast separation

On the right end set \(s=q^2/2\). For a homogeneous zero-energy solution \(H_\epsilon u=0\) define
\[
 Y_j=q^{-j}D^ju\quad(0\le j\le3),\qquad Z=q^{3/2}Y.
\]
Primes in the next two sections denote \(s\) derivatives unless an argument is explicitly indicated. The equation is exactly
\[
 Z'=(M_\epsilon+E_\epsilon(s))Z,\qquad
 M_\epsilon=i\begin{pmatrix}
 0&1&0&0\\0&0&1&0\\0&0&0&1\\
 \epsilon/c_\epsilon&0&-a_\epsilon/c_\epsilon&-b_\epsilon/c_\epsilon
 \end{pmatrix}.
\]
For \(j<3\), \(Y'_j=iY_{j+1}-jY_j/(2s)\). In the last row, solving for \(Y_4\) divides the scalar equation by \(q^4\). A Weyl commutation loses two powers of \(q\) relative to degree four, the quadratic terms lose two powers, and the constant terms lose four. The normalization \(Z=q^{3/2}Y\) adds \(3/(4s)\) times the identity. Hence \(E_\epsilon\) has a finite expansion in powers of \(s^{-1}\), starting at \(s^{-1}\), with differentiated bounds uniform near \(\epsilon=0\).

The eigenvalues of \(M_\epsilon\) are \(i\zeta\), where \(\zeta\) solves
\[
 -\epsilon+a_\epsilon\zeta^2+b_\epsilon\zeta^3+c_\epsilon\zeta^4=0.
\]
At \(\epsilon=0\) the two nonzero roots are complex conjugates, giving fast eigenvalues with real parts strictly separated from zero and of opposite signs. The slow cluster at zero consists of one nilpotent Jordan block of size two. For small positive \(\epsilon\) its roots are conjugates beginning with \(\pm i\sqrt{\epsilon/(-a_0)}\), by rescaling \(\zeta=\sqrt{\epsilon}\,z\) and applying the implicit function theorem to the simple limiting roots. The stable fast line, slow plane, and unstable fast line are thus uniformly separated spectral groups with ordered real parts. Their constant spectral projections are smooth up to zero. Choose smooth frames for these three spaces, making the constant matrix \(M=\operatorname{diag}(M_-,M_s,M_+)\). The transformed remainder \(E\) has the same bounds.

An exact block diagonalization is possible on \(s\ge S\), uniformly in the parameter. Let \(K\) be block off-diagonal and seek \(T=I+K\) and \(B=M+\operatorname{diag}(E+EK)\). The identity \(T'=(M+E)T-TB\) holds precisely when
\[
 K'=[M,K]+\operatorname{off}(E+EK-K\operatorname{diag}(E+EK)).
\]
On each off-diagonal block the constant operator is \(L_{ij}K=M_iK-KM_j\). Its spectrum is uniformly in one open half-plane, by the separation of the spectral groups. In its decaying time direction the exponential has a uniform norm bound \(C e^{-\gamma|s-t|}\) for some \(C,\gamma>0\). For example this follows by a finite-dimensional resolvent contour lying strictly within the corresponding half-plane, uniformly away from the compact family of spectra. This bound permits the slow Jordan block.

Integrate the block equation forward from \(S\) with zero initial value for the stable \(L_{ij}\), and backward from infinity for the unstable \(L_{ij}\). Both integral kernels send bounds of order \(t^{-j}\) to bounds of order \(s^{-j}\) for each fixed positive integer \(j\), with constants depending on \(j\). For the forward integral split at \(t=s/2\), using exponential decay on the earlier part. In the norm \(\sup_{s\ge S}s\|K(s)\|\), this integral map preserves a sufficiently large fixed ball and has Lipschitz constant \(O(S^{-1})\) on it. Every nonlinear term contains the factor \(E=O(s^{-1})\). Choose \(S\) large enough to obtain a contraction. Its solution is continuous in the parameter in this norm by uniform contraction and continuity of the exponential kernels, and smooth in \(s\) by the ODE. It makes \(T\) uniformly invertible.

The exact transformation also has differentiated asymptotic expansions to every fixed order. Substitute \(\sum_{j=1}^nK_j s^{-j}\) in the off-diagonal equation. At each order invert the same \(L_{ij}\) to obtain smooth uniformly bounded coefficients, with residual \(O(s^{-n-1})\). The difference between exact and truncated solutions satisfies the equation with this residual and a nonlinear correction Lipschitz with factor \(O(s^{-1})\). On a later half-line \(s\ge S_n\) integrate the stable blocks with their actual initial differences and the unstable blocks from infinity. The stable initial terms decay exponentially. The contraction in the weighted norm \(\sup_{s\ge S_n}s^{n+1}\|\cdot\|\) gives a remainder of order \(s^{-n-1}\). To justify the weighted ball despite its potentially large initial norm, one can cut off the nonlinear difference outside the known uniform \(O(s^{-1})\) bound for the two solutions. The resulting Lipschitz factor stays \(O(s^{-1})\) and the solution in the original \(\sup s\|\cdot\|\) space is unique. The weighted solution is therefore this same difference. The ODE, together with expansions taken to sufficiently high order, yields the differentiated remainder estimates. Thus each exact block has a full uniform differentiated expansion, despite the coalescence internal to the slow plane.

## Real scalar reduction of the slow plane

At zero energy the fourth-order self-adjoint expression has a conserved Hermitian Green pairing on solutions, obtained by multiplying its skew-Hermitian boundary form by \(i\) and choosing one orientation. In the \(Z\) variables its matrix has the expansion \(J_\epsilon(s)=J_{\epsilon,\infty}+O(s^{-1})\), with differentiated bounds. For a monomial \(c_j q^{4-j}D^j\) the leading Green sum in the orientation of the derivative of the characteristic polynomial is
\[
 c_j q^{4-j}\sum_{\ell=0}^{j-1}\overline{D^\ell u}D^{j-1-\ell}v.
\]
The common \(q^3\) factor in scaled jets is canceled by the two \(q^{3/2}\) normalizations. Coefficient derivatives and lower Weyl terms supply powers of \(q^{-2}\). At zero parameter, the slow generalized eigenspace has \(Y_2=Y_3=0\). The leading Green matrix on \((Y_0,Y_1)\) in this space is
\[
 \begin{pmatrix}0&a_0\\a_0&b_0\end{pmatrix}.
\]
Its determinant is \(-a_0^2<0\). Consequently the exact restricted slow form, obtained by substitution of the block embedding, is uniformly nondegenerate of signature \((1,1)\) for small parameter and large \(s\).

Choose a congruence making the restricted form equal to \(J=iJ_r\), where \(J_r=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\). This can be done first for the limiting constant form, smoothly in the parameter near zero. A local smooth congruence for the small remainder follows, for example, from \(U=(I+J^{-1}E_J)^{-1/2}\) when the form is \(J+E_J\). The convergent power series gives \(U^*(J+E_J)U=J\) because \(J^{-1}E_J\) is \(J\)-self-adjoint. The congruences are uniformly invertible with differentiated asymptotic expansions.

The slow generator \(A_s\) in these coordinates satisfies \(A_s^*J+JA_s=0\). Write \(A_s=X+iY\) with real matrices. Then \(X^{\mathsf T}J_r+J_rX=0\) and \(Y^{\mathsf T}J_r-J_rY=0\). In dimension two these equations mean \(X\) is real traceless and \(Y=\kappa I\) with real \(\kappa\). Remove the scalar phase \(\exp(i\int_S^s\kappa(t)dt)\). The real generator has a nonzero nilpotent constant part at the critical parameter. A fixed real determinant-one change of axes puts that part in upper triangular form with nonzero off-diagonal entry. Write the system as
\[
 \binom{y_0}{y_1}'=\begin{pmatrix}A&B\\C&-A\end{pmatrix}\binom{y_0}{y_1}.
\]
Here \(A,B,C\) have uniform differentiated expansions, and \(B\) is bounded away from zero for large \(s\) and small parameter. Eliminating \(y_1=(y_0'-Ay_0)/B\) gives
\[
 y_0''-(B'/B)y_0'-(A'+A^2+BC-A B'/B)y_0=0.
\]
Set \(y_0=\sqrt{|B|}\,w\). The equation becomes \(w''+V_s(s)w=0\) with
\[
 V_s(s)=-\gamma_\epsilon^2+\ell_\epsilon/s+O(s^{-2}).
\]
Indeed \(A_\infty^2+B_\infty C_\infty=\gamma_\epsilon^2\) is the square of the real part of either constant slow eigenvalue. The common imaginary part was removed by the scalar phase. Thus \(\gamma_\epsilon^2\asymp\epsilon\) and \(\gamma_0=0\). The coefficient \(\ell_\epsilon\) is continuous, and the remainder satisfies differentiated symbol bounds.

Now use \(w(s)=q^{1/2}y(q)\), \(s=q^2/2\). The exact real scalar equation reads
\[
 y_{qq}+V_\epsilon(q)y=0,\qquad
 V_\epsilon(q)=\widetilde d_\epsilon-\gamma_\epsilon^2 q^2+r_\epsilon(q),\qquad
 \widetilde d_\epsilon=2\ell_\epsilon,\qquad
 |r_\epsilon|+q|\partial_qr_\epsilon|\le Cq^{-2}.
\]
The change contributes \(-3/(4q^2)\) to the potential, included in the remainder.

The limiting constant \(\widetilde d_0\) is positive, as follows from the established critical asymptotic jets. At zero parameter the slow solutions satisfy
\[
 u=e^{\pm i\eta q}q^{-1+i\mu}(1+O(q^{-1})),\quad
 D^j u=e^{\pm i\eta q}q^{-1+i\mu}((\pm\eta)^j+O(q^{-1})),\quad 0\le j\le3 .
\]
Their exact fast unstable component vanishes, since it would grow exponentially. Their fast stable component can be subtracted without changing these asymptotics. The leading vector of \(Z\) is \(q^{1/2+i\mu}e^{\pm i\eta q}e_0\), where \(e_0\) spans the critical slow eigenline. The first scalar readout is nonzero on this line by the chosen companion form. The ratios \(Y_1/Y_0=\pm\eta/q+O(q^{-2}), Y_2/Y_0=O(q^{-2}), Y_3/Y_0=O(q^{-3})\) determine its logarithmic derivative: in the original constant companion matrix \(M_0 e_0=0\) and \(M_0 e_1=ie_0\), where \(e_j\) are the standard jet vectors. All derivative corrections to the transformation are \(O(s^{-2})\), and the removed phase at zero has \(\kappa=O(s^{-1})\). Conversion of \(\partial_s\) to \(q\partial_s=\partial_q\) therefore gives \(y_q/y\to\pm i\eta\). By the Riccati identity \((y_q/y)_q=-V_0-(y_q/y)^2\), its derivative tends to \(\eta^2-\widetilde d_0\). A convergent differentiable function with a limiting derivative has that derivative zero. This proves
\[
 \widetilde d_0=\eta^2>0.
\]
The scalar-to-fourth-order reconstruction is continuous in the parameter on fixed compact tail intervals. Uniformly for \(q\ge R\) with \(R\) large, it gives
\[
 |u(q)|\le Cq^{-1}(|y(q)|+q^{-1}|y_q(q)|).
\]
Indeed \(y_0=\sqrt{|B|}q^{1/2}y\) and \(y_1=(y_0'-Ay_0)/B\) are bounded by \(Cq^{1/2}(|y|+q^{-1}|y_q|)\). The inverse coordinate transformations are bounded, the scalar phase has unit modulus, and \(Z=q^{3/2}Y\).

## Decaying tails and phase winding

Fix \(R\) large independently of small positive \(\epsilon\) and put \(Q_\epsilon=\sqrt{\widetilde d_\epsilon}/\gamma_\epsilon\). Then \(Q_\epsilon\to\infty\). For \(q\ge2Q_\epsilon\), \(V_\epsilon\) is strictly negative and tends quadratically to minus infinity. There is a unique real decaying scalar solution up to scale, with positive decreasing representative there. One construction is to solve \(y''=-V_\epsilon y\) with \(y(2Q_\epsilon)=1,\ y(L)=0\) and let \(L\to\infty\). On the positive-potential half the finite solutions are positive, decreasing and convex. The initial slopes increase with \(L\) by the Wronskian comparison. They are bounded below by the slope at one fixed finite wall and above by zero. The limiting solution is decreasing and has limit zero, since a positive limit contradicts the lower bound on \(y''\) there. Its derivative tends to zero by convexity. The slope limit is locally continuous for positive \(\epsilon\). In fact, on any compact neighborhood of a fixed positive parameter the forbidden potential is uniformly bounded below by a positive constant and above on fixed bounded intervals. The fundamental solution \(v\) initialized by \(v(T)=0,v_q(T)=1\) at \(T=2Q_\epsilon\) grows at least as a fixed positive hyperbolic sine. The difference between the finite-wall and limiting slopes is the limiting value \(y(L)/v(L)\), bounded by the reciprocal of this hyperbolic sine. This gives locally uniform slope convergence and hence continuity. The Gaussian upper decay for positive \(\epsilon\) follows by comparison on sufficiently far tails with \(e^{-c q^2}\), with \(c>0\) chosen small enough that its second derivative divided by itself is below \(-V_\epsilon\). The same equation then bounds the derivative by integrating \(y''\) on that tail. In particular \(E(\infty)=0\) for the energy below.

Normalize the decaying real solution at \(R\) by \(y(R)^2+y_q(R)^2=1\). For \(R\le q\le Q_\epsilon/2\), its scalar energy
\[
 E(q)=y_q^2+V_\epsilon(q)y^2,\qquad E_q=(V_\epsilon)_q y^2
\]
is positive and controls \(y^2+y_q^2\), since \(V_\epsilon\) is uniformly bounded below by a positive constant there. The positive part of \((V_\epsilon)_q\) is bounded by \(Cq^{-3}\). Gronwall's inequality yields \(E\le C\) on this interval. Beyond \(Q_\epsilon/2\), the inequality \((V_\epsilon)_q\le-\gamma_\epsilon^2 q\) holds for sufficiently small \(\epsilon\), by the uniform remainder bound. The limiting energy zero at infinity gives
\[
 0\le E(q)\le C,\qquad
 \int_{Q_\epsilon/2}^\infty \gamma_\epsilon^2 q\,y(q)^2\,dq\le C .
\]
Consequently \(\int_{Q_\epsilon/2}^\infty y^2/q^2\le C/Q_\epsilon\), using \(\gamma_\epsilon^2Q_\epsilon^2=\widetilde d_\epsilon\). Also \(y_q^2=E-V_\epsilon y^2\le C+(C+\gamma_\epsilon^2q^2)y^2\), so \(\int_{Q_\epsilon/2}^\infty y_q^2/q^4\le C/Q_\epsilon^3\). Combined with the uniform interior bound and the reconstruction estimate, these give uniformly tight \(L^2\) tails along every parameter sequence tending to zero. For example for fixed \(L\) and \(Q_\epsilon>2L\) the part of \(\int_L^\infty |u|^2\) up to \(Q_\epsilon/2\) is bounded by \(C/L\), and the remainder by \(C/Q_\epsilon\). Along any subsequence with convergent normalized scalar initial line at \(R\), choose the signs consistently. ODE continuity gives convergence of the fourth-order jets on compact intervals. The tail estimates then give strong \(L^2\) convergence to the critical reconstructed solution.

Each of these critical slow directions is isotropic. In the normalized Green coordinates its two entries are real, so their pairing with themselves for \(iJ_r\) is zero. Conversely every isotropic complex line for \(iJ_r\) contains a real representative, since the two coordinates have real ratio (allowing a zero denominator). The phase removal and scalar transform are invertible. Thus real projective scalar initial directions correspond to all isotropic lines of the critical slow plane.

All these directions occur in the limit. Use the continuous unwrapped Prüfer phase of the decaying solution, starting at \(2Q_\epsilon\) in the quadrant where \(y>0,y_q<0\) and following it back to \(R\). Its terminal angle is bounded. On \([R,Q_\epsilon/2]\), \(V_\epsilon\) is uniformly bounded below by a positive constant. Sturm comparison with a constant positive potential gives at least \(c Q_\epsilon-C\) zeros there. To control the unwrapping even outside that interval, use a polar angle for \((y,y_q)\). At every zero of \(y\) its derivative has the same strict sign, since
\[
 \frac{d}{dq}\arg(y+i y_q)
     =\frac{-V_\epsilon y^2-y_q^2}{y^2+y_q^2}.
\]
Successive crossings of the axis \(y=0\) therefore count half-turns with one orientation, regardless of the potential between them. The unwrapped angle at \(R\) is continuous for positive parameter by the decaying slope continuity and the ODE. It has unbounded absolute value tending to infinity as \(\epsilon\downarrow0\). Every prescribed phase modulo \(\pi\) is attained along a parameter sequence tending to zero by the intermediate value theorem.

The exact fast stable block also gives a homogeneous solution with uniformly exponentially decaying \(Z\) in \(s\), when initialized with a fixed amplitude at \(S\). It has tight \(L^2\) tails and converges on compact intervals. A nonzero fast unstable component is excluded for square-integrable solutions because its simple leading companion eigenvector has nonzero first component and its exponential growth rate exceeds the uniform slow-block growth bound. At the critical parameter the fast stable solution is the zero-flux radical of the square-integrable tail space, as in the critical classification. The reconstructed scalar decaying solution at every positive parameter gives the other square-integrable direction. The decaying direction of its scalar equation has Gaussian decay in \(q\), ensuring square integrability in the original variables.

## Boundary domains and strong-resolvent convergence

At the first critical parameter, the preceding critical classification gives two slow square-integrable oscillatory solutions at each end and one fast decaying radical. The Green form on the two slow coefficients has signature \((1,1)\) at each end. Cutoff representatives of any basis of this two-plane produce elements of the maximal domain. Their four boundary coefficient classes, two per end, span the maximal/minimal quotient. Indeed their Green pairing has rank four by the nondegenerate slow forms and disjoint end supports, and the deficiency sum is four. Taking any isotropic line at each end gives a maximal isotropic two-dimensional plane in the total boundary space, and thus a self-adjoint extension. The fast decaying class lies in the minimal domain since its pairing with every class is zero.

For a convergent normalized right-end scalar line along \(\epsilon_j\downarrow0\), let \(u_j\) be the reconstructed zero-energy tail solution. Choose a smooth cutoff \(\chi\) vanishing before \(R\) and equal to one beyond \(R+1\), and set \(\phi_j=\chi u_j\) on the right end. The vector \(\phi_j\) lies in the unique subcritical self-adjoint domain. Its distributional differential expression is \([H_{\epsilon_j},\chi]u_j\), supported in a fixed compact interval, and is square integrable. Essential self-adjointness identifies the maximal and minimal domains. Local jet convergence and the uniform tail estimates show
\[
 \phi_j\longrightarrow\phi_0,\qquad
 H_{\epsilon_j}\phi_j\longrightarrow H_{0,\max}\phi_0
\]
in \(L^2\). Reflection gives the corresponding left-end representative, with the reflected critical boundary line. The two limiting representatives together with \(C_c^\infty(\mathbb R)\) form a graph core for the extension \(H_{\mathcal L}\) defined by these separated lines. On the compact smooth core vectors the Hamiltonians converge by coefficient continuity, and the two representatives have the graph approximants just constructed.

For any core vector \(\psi\), let its approximants be \(\psi_j\). They obey \(\psi_j\to\psi\) and \(H_{\epsilon_j}\psi_j\to H_{\mathcal L}\psi\). For \(z\in\mathbb C\setminus\mathbb R\), the uniform self-adjoint resolvent bound applied to \(g=(H_{\mathcal L}-z)\psi\) gives
\[
 \|(H_{\epsilon_j}-z)^{-1}g-\psi\|
 \le \frac{\|g-(H_{\epsilon_j}-z)\psi_j\|}{|\operatorname{Im}z|}
      +\|\psi_j-\psi\|\ \longrightarrow 0 .
\]
The set of these \(g\) is dense, so this proves strong-resolvent convergence. Every right-end isotropic line occurs by the phase winding result and produces a distinct extension. Conversely every sequence of parameters tending to zero has a further subsequence with a convergent normalized scalar direction by compactness of the real projective line. Its resolvent limit is one of the separated extensions above. Thus these are precisely the strong-resolvent cluster points. The two end lines are tied by reflection in this limit construction. The cluster result is for that reflection-related family of separated domains.

The full argument studies the actual fourth-order polynomial differential expression of the one-mode frozen Hamiltonian, using the exact slow block and its oscillatory phase. Convergence of nonautonomous propagators, domain selection by the full constraint, and inclusion of the other interacting modes are still open.

## Replay

Run the standard-library experiment:

```sh
python3 ch39-radiation-full-turning-phase.py
```

The script verifies the pinned quartic and critical-point certificate digests and reuses the exact Sturm and interval calculation for the first threshold. It then checks the companion matrix and its conserved leading Green matrix in rational fixtures, including the critical slow nilpotent and negative determinant, and the scalar elimination and change of variables. The exact block-contraction, uniform tail and graph-core convergence results use the written analytic proof above.
