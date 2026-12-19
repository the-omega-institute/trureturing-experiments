# Minimal graph estimate and frozen dissipative extensions of coupled radiation

Freeze the actual two-standing-mode marked ADM radiation polynomial at a strictly postcritical reading sufficiently close to its first principal transition. Include the free oscillator, cubic Wick interaction and quartic Wick interaction at fixed nonzero coupling. The critical pure-mode double direction has opened into the characteristic projective two-sphere with incoming and outgoing poles. The mixed transverse quadratic is uniformly negative definite there. We prove a coercive estimate for the minimal symmetric graph and construct a frozen maximal dissipative extension satisfying both sets of pure-ray boundary conditions.

[Actual coupled coefficients and energy drift](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Projective dynamics](https://github.com/the-omega-institute/trureturing-experiments/issues/2508) · [Coupled dissipation profile](https://github.com/the-omega-institute/trureturing-experiments/issues/2518)

## Hilbert graph and a quadratic escape observable

Work in the fixed canonical curvature quadratures \(Z=(q_1,\xi_1,q_2,\xi_2)\) on the Hilbert space \(\mathcal H=L^2(\mathbb R^2)\), with inner product antilinear in its first argument. Put \(W=1+N_1+N_2\), the Weyl operator with symbol \(w=|Z|^2/2\). Let \(P^w\) be the actual real polynomial generator, including the real analytic-time reparameterization and scalar phase. Its quartic part is \(p\), and its remaining terms have degree at most three. The minimal operator \(S\) is the closure of the expression on the finite product Hermite span \(\mathcal C\). This is a dense symmetric operator before closure. Put \(S^*=P_{\max}\). Its domain consists of those \(L^2\) vectors whose distributional differential expression belongs to \(L^2\). To see this, finite Hermite expansions approximate Schwartz functions in the Schwartz topology and compact smooth functions are dense in that topology by spatial cutoff approximation. Thus the closures on the finite Hermite span, Schwartz space and compactly supported smooth functions agree in the polynomial graph. The adjoint of the last symmetric core is the maximal distributional expression.

In the physical amplitude variables \(U=(A_1,W_1)\), \(R=A_2\), the chart of the characteristic sphere is
\[
 z=U/R,\quad r=W_2/R,\quad p=K R^4 G(z,r),\quad
 G=f(r)+z^{\mathsf T}M(r)z+f_X(z).
\]
The fixed-reading linear canonical amplitude chart has positive common Poisson factor \(\gamma\) in both blocks, and \(K>0\). On the characteristic sphere \(R\ne0\). Its slope lies in the interval between the two simple roots \(r_-<r_+\) of \(f\). The first-mode quartic \(f_X\) is strictly negative at nonzero inputs. The symmetric matrix \(M(r)\) is strictly negative definite throughout this slope interval. The projective radius and slope identities are
\[
 \{R,p\}=\gamma K R^3 G_r,\qquad
 \{r,p\}=\gamma K R^2 b,\qquad
 b=-4G+z\cdot G_z .
\]
On the characteristic \(G=0\), \(b=2z^{\mathsf T}M z+4f_X(z)= -2f(r)+2f_X(z)\le-2f(r)\).

Define \(c=(r_-+r_+)/2\), and choose the globally polynomial real homogeneous quadratic
\[
 m(Z)=R(cR-W_2).
\]
There is no division by \(R\) in this polynomial. Its bracket on the characteristic chart is
\[
 \{m,p\}=\gamma K R^4\big(2(c-r)G_r-b\big).
 \tag{1}
\]
On sufficiently short compact intervals immediately above the transition there are uniform positive bounds \(\kappa_M\) and \(C_M\) with \(-M(r)\ge\kappa_M I\), \(\|M_r(r)\|\le C_M\). The strict local maximum at the double root gives uniform constants \(0<d_1<d_2\) such that
\(-d_2\le f''(r)\le-d_1\) throughout the shrinking two-root interval. On the characteristic,
\[
 |z|^2\le f(r)/\kappa_M,\qquad
 G_r=f'(r)+z^{\mathsf T}M_r z.
\]
By concavity and the definition of \(c\),
\[
 2(c-r)G_r-b
 \ge 2 f(c)-2|c-r|(C_M/\kappa_M) f(r).
\]
Write \(d=r_+-r_-\). The second-derivative bounds and zero endpoint values imply \(f(c)\ge d_1 d^2/8\) and \(\max f\le d_2 d^2/8\). Indeed subtract the parabola \(d_j(r-r_-)(r_+-r)/2\) and use concavity or convexity of the difference with zero endpoint values. As \(|c-r|\le d/2\), the bracket coefficient is bounded below by
\[
 \frac{d^2}{8}\big(2d_1-(C_M/\kappa_M)d_2d\big).
 \tag{2}
\]
This is strictly positive immediately above the first opening. The lifted characteristic sphere on \(|Z|=1\) is compact and has \(|R|\) bounded below on each such compact time interval. Consequently \(\{m,p\}\ge c_0 w^2\) on the full characteristic set with \(Z\ne0\), with a positive uniform \(c_0\) on any fixed compact strictly postcritical subinterval chosen sufficiently close to the opening.

By continuity and compactness of the unit sphere and the time interval, choose positive constants \(C_0,c_1\) so that the homogeneous degree-four function
\[
 q_{\rm hom}(Z)=\{m,p\}+C_0\frac{p^2}{w^2}-2c_1 w^2
 \tag{3}
\]
is nonnegative everywhere away from the phase origin. To verify this, choose \(2c_1<c_0\) and a neighborhood of the normalized characteristic set where the strict bracket inequality persists. On its closed complement \(p^2/w^2\) has positive minimum on the unit sphere, and the other terms have bounded size. Increasing \(C_0\) gives (3) uniformly. Multiplying this homogeneous expression by a nonnegative smooth phase cutoff equal to one outside a compact neighborhood of zero gives a smooth nonnegative global symbol \(q\) of order four.

## Uniform graph coercivity

Use the global Weyl calculus with the Shubin symbol class \(\Gamma^j\), whose derivative estimates are
\(|\partial_Z^\alpha a|\le C_\alpha\langle Z\rangle^{j-|\alpha|}\).
Order-zero operators are bounded and products have the principal product with lower-order remainder. In the Weyl convention \(D_x=-i\partial_x\), the real commutator \(i[P^w,m^w]\) has principal symbol \(\{m,p\}\). The inverse harmonic oscillator is a symbol operator of order \(-2\) with principal part \(1/w\) outside a compact phase neighborhood. These statements apply uniformly to bounded families of symbol seminorms and are standard consequences of the global Weyl calculus. In particular one may construct its principal inverse by the elliptic global parametrix for \(w\). [Global harmonic oscillator symbol calculus](https://arxiv.org/abs/1306.6866)

Set \(M_0=m^w\). It maps \(D(W)\) boundedly into \(\mathcal H\), since \(M_0W^{-1}\) has order zero. On the Schwartz core define \(T=W^{-1}P^w\), an order-two expression. Its square form \(T^*T\) on the core has principal symbol \(p^2/w^2\), with lower terms of order at most three. Combining the previous calculus with (3), on that core we have the quadratic form identity
\[
 i[P^w,M_0]+C_0 T^*T-2c_1W^2=q^w+E^w,
 \qquad E\in\Gamma^3 .
 \tag{4}
\]
The highest lower contribution of order three can come from the cubic Wick term. The pure quartic commutator with a quadratic polynomial has its Poisson bracket exactly by the finite Weyl commutator formula. The Weyl square \(W^2\) has principal symbol \(w^2\). All error seminorms are uniform on the compact interval.

Here the nonnegative symbol \(q\) gives a form lower bound without any locality assumption on the state. Its anti-Wick quantization is the positive coherent-state integral of \(q(Z)|g_Z\rangle\langle g_Z|\) with phase measure \((2\pi)^{-2}dZ\), finite as a quadratic form on Schwartz vectors. Its Weyl symbol is the Gaussian convolution \(e^{\Delta_Z/4}q\). The difference from \(q\) is of order two by Gaussian Taylor expansion through first order with vanishing first Gaussian moment. Its derivative estimates use the uniform order-four symbol bounds, with the Gaussian tail outside \(\langle Z\rangle/2\) rapidly decreasing. Thus \(q^w+E^w\) is the sum of a positive form and an order-three bounded-seminorm symbol family.

For any symmetric order-three family \(F^w\), the operator \(W^{-1}F^w W^{-1}\) has order \(-1\) and is uniformly approximable in norm by finite-dimensional compressions. For clarity, at large phase radius a symbol cutoff of an order-\(-1\) family has order-zero operator norm bounded by a constant times the inverse cutoff radius. The complementary bounded-phase symbol family is precompact in phase \(L^2\) by its derivative bounds, and its Weyl operators are precompact in Hilbert-Schmidt norm. Approximating these compact operators uniformly by the finite Hermite projections proves the assertion. Since those projections commute with \(W\), for each \(\eta>0\) there is a uniform bound
\[
 |\langle v,F^w v\rangle|
 \le\eta\|Wv\|^2+C_\eta\|v\|^2
 \tag{5}
\]
on the core. Indeed sandwich the normalized operator between finite projections and bound its remaining norm by \(\eta\). This gives the sharp lower-order control directly.

Choose \(\eta=c_1\) in (5) after absorbing the anti-Wick difference of \(q\) into \(E\). Equation (4) yields
\[
 c_1\|Wv\|^2
 \le \langle v,i[P^w,M_0]v\rangle
          +C_0\|W^{-1}P^w v\|^2+C\|v\|^2.
\]
The first pairing has absolute value at most \(2\|P^w v\|\|M_0v\|\) by symmetry of the two expressions on Schwartz vectors. The inverse oscillator has norm at most one. Therefore the right side is at most
\(C\|P^wv\|\|Wv\|+C_0\|P^wv\|^2+C\|v\|^2\).
Young's inequality absorbs half the left side. We conclude the uniform minimal graph estimate
\[
 \boxed{\quad \|Wv\|\le C_I\big(\|P^w v\|+\|v\|\big) .\quad}
 \tag{6}
\]
It holds on the finite Hermite span and Schwartz space and hence, by graph closure and closedness of \(W\), on the whole minimal domain \(D(S)\).

## Exact minimal-domain characterization

The estimate and the definition of \(P_{\max}\) give one inclusion in
\[
 \boxed{\quad D(S)=D(P_{\max})\cap D(W).\quad}
 \tag{7}
\]
For the other inclusion take \(u\in D(P_{\max})\cap D(W)\). Let \(\chi\) be a fixed smooth compactly supported real cutoff on \([0,\infty)\), identically one near zero. The vectors \(u_L=\chi(W/L)u\) have finite Hermite support and tend to \(u\) in \(D(W)\) and in \(\mathcal H\). Since \(P^w\) is a polynomial of degree at most four in the canonical letters, its Hermite matrix has finitely many occupation increments, all of total size at most four. Its entries are bounded by a constant times \(W^2\) in each row, uniformly in the time interval, from the raising and lowering formulas. The commutator with \(\chi(W/L)\) therefore has fixed bandwidth and row entries bounded by \(C W\) on a shell \(aL-4\le W\le bL+4\) for fixed \(a,b>0\). Indeed adjacent weights differ by \(O(1/L)\) by the mean value theorem, and the row weights on this shell are comparable to \(L\). The finite-overlap Cauchy-Schwarz inequality gives
\[
 \|[P^w,\chi(W/L)]u\|
 \le C\|{\bf1}_{W\ge aL-8}W u\|\longrightarrow0.
\]
The equality \(P^w u_L=\chi(W/L)P_{\max}u+[P^w,\chi(W/L)]u\) holds by distributional testing, or directly in the finite-width matrix. The first term tends to \(P_{\max}u\) in \(\mathcal H\). Thus \(u_L\to u\) in the maximal graph, proving (7).

The embedding \(D(S)\hookrightarrow D(W)\) is uniform on the compact strict interval, and \(D(S)\hookrightarrow\mathcal H\) is compact because the harmonic oscillator inverse is compact. Any fixed polynomial differential expression of degree at most two acts boundedly on the minimal graph by (6). These estimates concern the minimal graph. A moving maximal extension requires additional boundary information.

## Frozen extension respecting both pure-ray constraints

At a fixed strictly postcritical reading, use the pure-ray references with both spatial ends and every transverse Hermite index from the preceding frozen channel construction. The outgoing and incoming finite spans \(O_0,I_0\) have respective negative and positive definite flux in the maximal domain. With
\[
 \mathcal B(u,v)=\langle u,P_{\max}v\rangle-
                      \langle P_{\max}u,v\rangle,
\]
their boundary forms are \(-ig_o\delta_{jk}\) for outgoing channels, with \(g_o>0\), and \(-ig_i\delta_{jk}\) for incoming channels, with \(g_i<0\). The cross boundary form between these spans is zero by the pure-root divided difference. This also holds in either first-oscillator parity sector.

We recall the graph-orthogonal von Neumann decomposition of a closed densely defined symmetric operator, with deficiency spaces
\[
 N_+=\ker(S^*-i),\qquad N_-=\ker(S^*+i),\qquad
 D(S^*)=D(S)\dotplus N_+\dotplus N_-.
\]
Each deficiency space has its ordinary Hilbert norm, equal to the graph norm divided by \(\sqrt2\). The boundary form vanishes against the minimal domain, and on the resulting graph quotient it is
\[
 \mathcal B((x_+,x_-),(y_+,y_-))
      =2i\big(\langle x_+,y_+\rangle-\langle x_-,y_-\rangle\big).
 \tag{8}
\]
The images of \(O_0,I_0\) in this quotient retain strict definiteness. Outgoing vectors therefore uniquely specify a contraction \(K_0:X_0\subset N_-\to N_+\), with image pairs \((K_0x,x)\). Strict positivity of the incoming form likewise specifies a contraction \(L_0:Y_0\subset N_+\to N_-\), with image pairs \((y,L_0y)\). These operators extend continuously to \(X=\overline{X_0}\) and \(Y=\overline{Y_0}\). Cross orthogonality and (8) give
\[
 \langle K_0x,y\rangle=\langle x,L_0y\rangle
 \qquad (x\in X,\ y\in Y).
 \tag{9}
\]

A contraction \(K:N_-\to N_+\) extending \(K_0\) and satisfying \(K^*|_Y=L_0\) now follows from contractive operator-matrix completion. We include the construction to identify precisely how both sign constraints enter. In the decompositions \(N_-=X\oplus X^\perp\), \(N_+=Y\oplus Y^\perp\), the desired matrix has the specified row \([A\ B]\) and column \([A\ C]^{\mathsf T}\) supplied by (9). Both are contractions. Consequently
\[
 BB^*\le I_Y-AA^*,\qquad C^*C\le I_X-A^*A.
\]
Let \(D_A=(I_X-A^*A)^{1/2}\), \(D_{A^*}=(I_Y-AA^*)^{1/2}\). Douglas factorization gives contractions \(B_1:X^\perp\to Y\) and \(C_1:X\to Y^\perp\) with \(B=D_{A^*}B_1\), \(C=C_1D_A\). For example define the contraction \(D_{A^*}y\mapsto B^*y\) on the range of \(D_{A^*}\), using the displayed inequality, extend to its closure and by zero on the orthogonal complement, then take the adjoint to obtain \(B_1\). The construction for \(C_1\) uses the other inequality directly.

The identity \(A D_A=D_{A^*}A\) follows first for polynomial functions by \(A(A^*A)^j=(AA^*)^j A\) and then for the continuous square-root function by uniform polynomial approximation. It verifies unitarity of the middle operator in
\[
 K=
 \begin{pmatrix}I_Y&0\\0&C_1\end{pmatrix}
 \begin{pmatrix}A&D_{A^*}\\D_A&-A^*\end{pmatrix}
 \begin{pmatrix}I_X&0\\0&B_1\end{pmatrix}.
 \tag{10}
\]
The middle operator maps \(X\oplus Y\) onto \(Y\oplus X\). Multiplying its two adjoint products gives identity by the defect-square and intertwining identities. Both outside factors are contractions. Thus (10) gives the required contraction, with fourth block \(-C_1 A^*B_1\). This is the usual contractive completion of the partially prescribed row and column. [Operator-matrix completion](https://repository.gatech.edu/bitstreams/45f0199f-9348-4b46-9f35-3d292092cf30/download)

Define \(S_{\rm out}=S^*|_{\mathcal D_{\rm out}}\), where
\[
 \mathcal D_{\rm out}=D(S)\dotplus\{Kx+x:x\in N_-\}.
\]
It is closed since the graph of the bounded contraction is closed in the maximal graph quotient. For its vectors \(u\), (8) gives
\(\operatorname{Im}\langle u,S_{\rm out}u\rangle\le0\).
In fact \(-iS_{\rm out}\) is maximal dissipative. One direct proof uses the surjectivity criterion at the spectral point \(i\) for \(S_{\rm out}\). The operator \(i-S\) has closed range, because \(\|(i-S)v\|^2=\|v\|^2+\|Sv\|^2\). Its range orthogonal complement is \(\ker(-i-S^*)=N_-\). On \(Kx+x\) the operator \(i-S^*\) equals \(2ix\), since \(Kx\in N_+\). Hence \((i-S_{\rm out})\mathcal D_{\rm out}=\mathcal H\). Multiplication by \(-i\) gives surjectivity of \(1+iS_{\rm out}\), and the closed dissipative operator \(-iS_{\rm out}\) generates a contraction semigroup.

This realization contains the minimal domain and all pure-outgoing reference vectors. Every vector of its domain has zero boundary form against all pure-incoming references by \(K^*|_Y=L_0\). The same argument applies within each parity sector. The construction produces at least one frozen extension with the desired two-sign constraints, allowing further undetermined boundary components.

## Complete frozen dissipation norm

On \(\mathcal D_{\rm out}\) the Hermitian form
\[
 H_{\rm flux}(u,v)=i\mathcal B(u,v)
\]
is positive semidefinite. In the graph coordinates of the preceding extension it is exactly
\[
 H_{\rm flux}(u,v)=
 2\langle (I-K^*K)^{1/2}x,(I-K^*K)^{1/2}y\rangle .
\]
Thus its quotient by its null space and completion is a Hilbert space, canonically identified with the closure of the range of \(\sqrt{2}(I-K^*K)^{1/2}\) in \(N_-\). Each pure-outgoing reference divided by \(\sqrt{g_o}\) represents a unit vector in this trace Hilbert space. The orthogonality and Bessel inequality for their countable family give
\[
 \boxed{\qquad
 \sum_j\frac{|\mathcal B(b_j,u)|^2}{g_o}
 \le -2\operatorname{Im}\langle u,S_{\rm out}u\rangle .
 \qquad}
\]
The graph norm bounds the right side by \(2\|u\|\|S_{\rm out}u\|\). The finite pure-outgoing span embeds isometrically, in its flux norm, into the trace completion. Existing fixed-index reference estimates also give a graph-domain lift for sequences with the stronger summability weight \((1+n)^{10}\) at each end.

The possible further boundary components are the remaining problem in identifying a moving physical realization. Equality in the Bessel estimate would require completeness of the pure-ray references in the full dissipative trace space. A Hilbert-space graph lift for arbitrary square-summable outgoing coefficients would require a norm estimate uniform in the transverse index. The minimal graph estimate does not give this lift. Identification of a locally stable family of such extensions with the real weak cutoff evolution requires these additional estimates or another uniqueness argument. In particular the frozen existence theorem by itself does not settle ordered composition at every intermediate time.

## Exact replay

The accompanying standard-library Python script uses the pinned two-standing rational coefficients, single-standing Sturm certificate, interval arithmetic, and global characteristic sign certificate. Supply their respective paths using the named --two, --single, --critical, and --ray arguments if the scripts are in separate directories.

At \(X=0.02746\) it verifies both simple characteristic poles, a root separation between \(0.014\) and \(0.016\), \(-0.046<f''<-0.044\), \(-M\ge0.002I\), and \(\|M_r\|<0.05\) on the enclosing slope interval. The strict lower bound in (2) is \(4263/2500000000\). All checks use rational intervals. The four exact global mixed-sign subdivision charts also pass. A separate rational fixture tests the prescribed row and column in (10) with \(A=3/5\), \(B=C=4/5\), yielding fourth block \(-3/5\). The resulting matrix is orthogonal and satisfies the prescribed two blocks. The analytic arguments (3)–(7) establish the uniform minimal graph estimate, and (8)–(10) establish the frozen extension and its trace quotient.
