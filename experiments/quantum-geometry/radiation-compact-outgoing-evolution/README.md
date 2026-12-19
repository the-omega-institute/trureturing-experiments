# Compactness and smoothing of the actual outgoing radiation evolution

Consider the inversion-even marked ADM radiation quartic restricted to one standing scalar mode, with its free curvature oscillator, pure quartic Wick term and fixed nonzero real coupling. The unique weak limit of the real hard occupation propagators has an ordered contraction evolution law across the first repeated characteristic direction. On compact strictly postcritical intervals the outgoing-domain construction and the Hermite transform of its configuration chirp give a dense class of source vectors with one outgoing occupation coefficient and a weighted square-summable remainder. This makes it possible to bound the time spent at large occupations. [Actual radiation Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Complex-shift uniqueness](https://github.com/the-omega-institute/trureturing-experiments/issues/2476) · [Outgoing evolution](https://github.com/the-omega-institute/trureturing-experiments/issues/2492)

We prove that on each compact strictly postcritical forward interval the integrated occupation probability above radius \(R\) is at most \(C R^{-1}\) times the initial squared norm. The estimate extends to arbitrary Hilbert-space inputs. Each positive-duration strictly postcritical evolution operator is consequently compact and belongs to every Schatten class of positive exponent. Composition gives the same operator property for every crossing evolution whose target is strictly after the first threshold and whose duration includes a positive-length postcritical subinterval. In particular some finite-support initial vector has strict norm loss even when the source is at or before the threshold, and the norms of the outputs along any orthonormal initial sequence tend to zero.

## The recurrence and its boundary estimate

Use the analytic reparameterized time \(t\) and scalar phase of the preceding outgoing construction. Work in one parity \(\varepsilon\in\{0,1\}\), with occupation \(n=2k+\varepsilon\) and Hilbert space \(\ell^2(\mathbb N_0)\). On a compact interval \(I\) strictly after the first threshold, small enough to retain the two separated simple real directions, the Hamiltonian has the finite-band row
\[
 (A(t)u)_k=\sum_l A_l(t,k)u_{k+l},
 \qquad A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1).
\tag{1}
\]
Absent indices below zero contribute nothing. The row width is at most two in parity coordinates. The coefficients and the asymptotic bounds are uniform on \(I\), and the leading polynomial is
\[
 p(t,\theta)=\sum_l\alpha_l(t)e^{il\theta}.
\]
It is real, smooth and has just two simple zeros on the angle circle, with derivatives \(p_\theta(t,\theta_o)>0>p_\theta(t,\theta_i)\). These properties follow from the first-threshold classification. Angles can be lifted smoothly locally along the compact interval. The argument allows either actual band width and also zero extreme coefficients, provided the two unit roots are simple and separated. No division by an extreme coefficient is used in the multiplier construction below.

Write \(V(t,s)\) for the actual real weak cutoff limit. It is a contraction evolution, strongly continuous on fixed inputs, and satisfies the finite-coordinate Schrödinger equation. For each fixed source time \(s\) strictly postcritical there is a dense source domain on which
\[
 u(t)=V(t,s)\psi,\qquad
 u_k(t)=c(t)e^{ik\theta_o(t)} k^{-1+i\nu_o(t)}+e_k(t),
 \qquad
 \sup_{t\in[s,T]}\sum_{k\ge1} k^2|e_k(t)|^2<\infty .
\tag{2}
\]
Here \(T\) is the right endpoint of a compact strictly postcritical interval containing \(s\). The coefficient of the outgoing branch is normalized in parity occupation coordinates. The incoming coefficient is zero. Its exact outgoing flux identity gives
\[
 \int_s^T p_\theta(t,\theta_o(t))|c(t)|^2\,dt
       =\|\psi\|^2-\|V(T,s)\psi\|^2\le\|\psi\|^2 .
\tag{3}
\]
In (2) the weighted error bound may depend on the dense graph-domain source. Since \(p_\theta(t,\theta_o)\) is positive and uniformly separated from zero, the coefficient has the uniform estimate
\(\int_s^T|c(t)|^2dt\le C_I\|\psi\|^2\). The density extension below will only use this uniform estimate.

The Hermite transform result supplies (2) from the actual one-standing-mode configuration-space outgoing domain. It turns the dynamic chirp \(q^{-3/2+i\mu}e^{iy_o q^2/2}\) into the outgoing occupation branch with \(\nu_o=\mu/2\) and coefficient \(C_\varepsilon c_o\), where \(|C_\varepsilon|^2=(1+y_o^2)/4\). The flux conversion is \(p_\theta|C_\varepsilon|^2=2\,\partial_y P_{4,t}(1,y_o)\), which accounts for both configuration ends of the parity vector. The remainder belongs to the oscillator graph domain because its weighted Hermite coefficients are square summable. Thus the bounds assumed in (2)–(3) are available for the real evolution on a dense class and do not assume uniform occupation moments for arbitrary inputs.

## A bounded observable with a positive shell commutator

There exists a smooth-in-time strictly positive real trigonometric polynomial \(a(t,\theta)\), with a fixed finite set of harmonics, such that
\[
 \int_0^{2\pi}a(t,\theta)p(t,\theta)\,d\theta=0 .
\tag{4}
\]
For an explicit construction, choose smooth midpoint angles of the positive and negative arcs of \(p(t,\cdot)\). The signs at these points are strictly separated from zero uniformly on the compact time interval. Let \(a^\pm(t,\theta)\) be the same sufficiently high-degree Fejér kernel translated to the respective midpoint, plus a small strictly positive constant. The Fejér approximate identity applied to the smooth family \(p\) gives strict opposite signs
\[
 I_+(t)=\int a^+p>0,\qquad I_-(t)=\int a^-p<0
\]
uniformly, by taking the degree large and the added constant small. Then
\(a=-I_- a^+ + I_+ a^-\) is strictly positive, and satisfies (4). All coefficients depend smoothly on time with their derivatives bounded on \(I\).

By (4) there is a real finite trigonometric polynomial \(f(t,\theta)\) with
\[
 f_\theta=-a p .
\]
Choose its additive constant so \(f(t,\theta_o)=-f(t,\theta_i)>0\). Indeed \(f\) increases where \(p<0\) and decreases where \(p>0\). Its unique maximum is at the outgoing angle, its unique minimum at the incoming angle, and their difference is positive, uniformly on \(I\). In this convention \(p_\theta f>0\) at both unit roots. Compactness and root separation imply there are constants \(C_0,d_0>0\) such that
\[
 d(t,\theta):=p_\theta(t,\theta)f(t,\theta)+C_0p(t,\theta)^2
        \ \ge d_0 .
\tag{5}
\]
In neighborhoods of the roots the first term is strictly positive. Away from those neighborhoods the second term dominates any negative part of the first when \(C_0\) is sufficiently large.

Fix a smooth nondecreasing real function \(\chi\) with values zero for \(x\le1/2\), one for \(x\ge3\), and with \(\chi'\ge b_0>0\) on \([1,2]\). For \(R\ge1\) define
\[
 g_R(k)=1+\lambda\chi(k/R),
 \qquad M_R(t)=\tfrac12\big(F(t)g_R+g_RF(t)\big).
\tag{6}
\]
Here \(g_R\) acts diagonally and \(F\) is the half-line Toeplitz matrix with row symbol \(f\), namely \(F_{k,k+j}=f_j\) from \(f(\theta)=\sum_j f_j e^{ij\theta}\). Both are bounded self-adjoint matrices and \(\lambda>0\) will be fixed small. The bandwidth is independent of \(R\). The norms of \(M_R\) and \(\partial_tM_R\) are bounded uniformly over all parameters.

We compute the row symbol of the commutator \(i[A,M_R]\). On a row away from the lower endpoint the product pair of the \(l\)-th shift of \(A\) and the \(j\)-th shift of \(F\) has leading difference
\[
 \alpha_l f_j\bigl[k^2 l\,g_R'(k)-2k j\,g_R(k)\bigr] .
\]
For the first term, compare the radial multipliers
\([g_R(k+l)+g_R(k+l+j)]/2\) and
\([g_R(k)+g_R(k+j)]/2\) from the two product orders. Their first Taylor difference is \(l g_R'(k)\). For the second term use the difference between the principal occupation factors \(k^2\) and \((k+j)^2\). All shifts are bounded independently of \(R\). The leftover terms are bounded uniformly in \(k,R,t\). In particular the second radial derivatives have size \(O(R^{-2})\), and the first derivatives have size \(O(R^{-1})\) only where \(k\) is comparable to \(R\) up to the fixed shifts. Thus \(k^2g_R''\) and \(kg_R'\) across the transition are uniformly bounded. The degree-one row terms in (1) have commuting scalar principal products, leaving at most bounded terms from their radial differences and shift derivatives. The bounded row remainder in (1) contributes bounded terms. Rows within the fixed bandwidth of the lower endpoint also contribute at most uniformly bounded operators because their \(k\)'s are bounded. All such errors have fixed bandwidth, so uniform bounds on entries give a uniform operator norm.

Using \(\sum l\alpha_l e^{il\theta}=-ip_\theta\) and the corresponding identity for \(f\), multiplication by \(i\) gives the leading row symbol
\[
 C_R(t,k,\theta)
    =k^2 g_R'(k)p_\theta f-2k g_R(k)p f_\theta
    =2k g_R(k)a p^2+\lambda\frac{k^2}{R}\chi'(k/R)p_\theta f.
\tag{7}
\]
This formula fixes the commutator sign in the convention where the outward velocity is \(p_\theta(t,\theta_o)>0\).

The real part of the row-symbol matrix quadratic form in (7), tested on finite sequences, is bounded below by
\[
 C_I R\|P_{[R,2R]}v\|^2-C_I'\|v\|^2 ,
\tag{8}
\]
with \(C_I>0\) independent of \(R\). Here \(P_{[R,2R]}\) projects to the inclusive integer shell. To prove (8) directly, let \(a_0>0\) be at most the minimum of \(a\) on the compact time-angle cylinder. Use (5) to write (7) as the sum
\[
 \begin{split}
 &2k g_R(k)(a-a_0)p^2\\
 &+\left[2a_0 k g_R(k)-\lambda C_0(k^2/R)\chi'(k/R)\right]p^2\\
 &+\lambda(k^2/R)\chi'(k/R)d .
 \end{split}
\tag{9}
\]
All radial factors are nonnegative when \(\lambda\) is sufficiently small, since \(k\chi'(k/R)/R\) is uniformly bounded and \(g_R\ge1\). All three angular factors are real nonnegative finite trigonometric polynomials. A half-line Toeplitz matrix \(T_h\) of a nonnegative real trigonometric polynomial \(h\) is positive, as follows by extending finite sequences by zero and integrating \(h\) against the squared modulus of their Fourier polynomial. For each radial factor \(w(k)\) in (9) use the positive form \(\sqrt w T_h\sqrt w\). Its entries differ from the row symbol \(w(k)h_j\) by at most
\[
 |h_j|\,|\sqrt{w(k)w(k+j)}-w(k)|
 \le |h_j|\,|w(k+j)-w(k)|.
\]
Every \(w\) in (9) has a uniformly bounded derivative on the occupation half-line, including at the radial transition, so these differences yield a bounded finite-band error uniform in \(R,t\). For the last term, \(T_d\ge d_0\,1\) by (5). Its radial factor is at least \(\lambda b_0 R\) on \(R\le k\le2R\). These statements prove (8). Combining the bounded Taylor and quantization errors gives a constant \(C\) with
\[
 \langle v,i[A(t),M_R(t)]v\rangle
   \ge c R\|P_{[R,2R]}v\|^2-C\|v\|^2
\tag{10}
\]
for all finite sequences \(v\), uniformly on \(I\).

## Finite-test energy identity and the outgoing edge

The real trajectory need only solve the weak finite-coordinate equation. For a graph-domain source in (2), use the finite observable \(P_L M_R(t)P_L\) where \(P_L\) retains indices \(0,\ldots,L\). Its scalar expectation is continuously differentiable, since all the tested coordinates satisfy smooth finite-row equations and the test has a smooth finite matrix. The exact identity is
\[
 \begin{split}
 \frac{d}{dt}\langle u,P_L M_R P_Lu\rangle
   =\langle u,P_L(\partial_t M_R)P_Lu\rangle
       +\langle u,i[A,P_L M_R P_L]u\rangle .
 \end{split}
\tag{11}
\]
The commutator is interpreted by its finite rows. No differentiability of the entire real \(u(t)\) in the fixed oscillator Hilbert space is needed. In the antilinear-first inner-product convention, \(i\dot u=Au\) gives the sign \(i[A,M]\) on the right-hand side.

Expand it algebraically as
\[
 [A,P_L M_R P_L]
 =P_L[A,M_R]P_L+[A,P_L]M_R P_L+P_L M_R[A,P_L].
\tag{12}
\]
The latter two terms form a finite-interface contribution \(E_{R,L}\), supported on a fixed-width block near \(L\), since both matrices have finite bandwidth. Its entries are bounded by \(C(1+L)^2\) uniformly in \(R,t\), using (1) and the uniform entries of \(M_R\). Consequently
\[
 |\langle u,iE_{R,L}u\rangle|
 \le C(1+L)^2\sum_{|k-L|\le b}|u_k|^2
\tag{13}
\]
for a fixed \(b\). The actual outgoing expansion (2) bounds this error uniformly after integrating time and sending \(L\) to infinity. For each fixed shift \(j\), the contribution of \((L+j)e_{L+j}(t)\) tends to zero in \(L^2_t\), by dominated convergence and the graph remainder bound. The leading outgoing term has modulus \(|c(t)|/(L+j)\). Thus (3) gives
\[
 \limsup_{L\to\infty}
   \int_s^T|\langle u,iE_{R,L}u\rangle|\,dt
 \le C\int_s^T|c(t)|^2dt\le C_I\|\psi\|^2 ,
\tag{14}
\]
uniformly in \(R\). This is the step using the exact outgoing-domain evolution. An earlier reflecting hard-wall multiplier argument had two undetermined boundary directions. Here the tail error vanishes in the required time norm, and the remaining boundary term is controlled by the physical norm flux.

The bulk term in (12) can be estimated using (10) on \(P_Lu\). Integrate (11) from \(s\) to a later target \(t\), use the uniform \(M_R,\partial_tM_R\) bounds and the contractive trajectory norm. For \(L\ge 2R\) the shell appearing in (10) is retained. Taking \(L\to\infty\) with fixed \(R\), (14) and the lower-order terms therefore yield
\[
 \boxed{\quad
 R\int_s^t \|P_{[R,2R]}V(r,s)\psi\|^2\,dr
      \le C_I\|\psi\|^2 .
 \quad}
\tag{15}
\]
The constant is independent of the source vector on its dense graph class and of the radius. All computations before the \(L\to\infty\) limit have involved finite tests on the exact weak real trajectory. In particular they impose no replacement boundary condition on the finite hard sections.

For an arbitrary Hilbert input approximate by the dense graph-domain sources at \(s\). The trajectories converge uniformly in Hilbert norm by contraction, so the same inequality holds for every input and every shell. Summing over \(R,2R,4R,\ldots\), whose reciprocal radii have sum \(2/R\), gives
\[
 \int_s^t \|P_{\ge R}V(r,s)\psi\|^2\,dr
       \le \frac{C_I'}{R}\|\psi\|^2 .
\tag{16}
\]
Overlaps at shell endpoints only strengthen the upper bound. One consequence is an integrated weighted occupation bound for every power strictly below \(1/2\) on the Hilbert norm, by multiplying the dyadic shell estimates by the corresponding dyadic weights and summing. The unweighted tail bound (16) suffices for compactness.

## Compact evolution and high-occupation loss

For \(t>s\) strictly postcritical, let \(\psi_j\) be a bounded weakly null sequence in Hilbert space. For any fixed occupation radius \(R\), the finite projection \(P_{<R}V(r,s)\psi_j\) converges to zero in Hilbert norm at every \(r\), by weak convergence and finite rank. Contractivity and dominated convergence give the same convergence in the integrated squared norm on \([s,t]\). Estimate (16) bounds the complementary integral by \(C_I' R^{-1}\sup_j\|\psi_j\|^2\), uniformly in \(j\). Sending \(j\to\infty\) and then \(R\to\infty\) proves
\[
 \int_s^t\|V(r,s)\psi_j\|^2dr\longrightarrow0 .
\]
By ordered composition and contraction the norms are nonincreasing with target time. In particular
\[
 (t-s)\|V(t,s)\psi_j\|^2
       \le\int_s^t\|V(r,s)\psi_j\|^2dr\longrightarrow0 .
\tag{17}
\]
Thus \(V(t,s)\) is compact, by the criterion that a bounded Hilbert-space operator is compact precisely when it sends weakly null bounded sequences to norm-null sequences.

If the source is at or before the first threshold and the target is strictly after it, choose a strictly postcritical intermediate time \(r\) with \(s<r<t\). The factorization \(V(t,s)=V(t,r)V(r,s)\) makes the full crossing operator compact as well. In particular it cannot be an isometry on its infinite-dimensional source Hilbert space. For any orthonormal sequence \(\psi_j\), weak convergence to zero and compactness give \(\|V(t,s)\psi_j\|\to0\). This applies in particular to the sequence of single Hermite occupation inputs in each parity. For every fixed crossing pair there are finite-support inputs exhibiting strict norm loss. Their deficits along that orthonormal sequence tend to one. The same conclusions hold in the original conformal time coordinates, since the scalar phase does not change compactness or norms and the real time change preserves positive-duration strict postcritical subintervals.

## Singular-value estimates

There is a quantitative finite-rank approximation to the compact evolution on each compact strictly postcritical segment \([s,t]\). Use ordered composition to write
\[
 V(t,s)=\frac1{t-s}\int_s^t V(t,r)V(r,s)\,dr
\tag{18}
\]
in strong vector integrals. Insert the finite projection \(P_{<R}\) between the factors. The omitted part is bounded in operator norm by
\[
 (t-s)^{-1}
  \sup_{\|\psi\|\le1}\int_s^t\|P_{\ge R}V(r,s)\psi\|\,dr
       \le C_{s,t}R^{-1/2}
\tag{19}
\]
by Cauchy-Schwarz and (16). Let \(L_R(r)=V(t,r)P_{<R}V(r,s)\). Its rank is at most \(R\) in a parity. Both time dependencies of this finite-rank integrand have uniform operator-norm bounds for their differences.

Indeed the finite row bound (1) gives
\(\|P_{<R}A(r)\|_{\ell^2\to\ell^2}\le C(1+R)^2\) and
\(\|A(r)P_{<R}\|_{\ell^2\to\ell^2}\le C(1+R)^2\), uniformly in \(r\), because the finite support extends by at most the fixed bandwidth. The first is an estimate of the bounded finite row matrix, and the second of its adjoint column matrix. The finite-coordinate equation and integration against fixed vectors give
\[
 \|P_{<R}(V(r,s)-V(r',s))\|
     \le C(1+R)^2|r-r'|.
\tag{20}
\]
To check the other variable, integrate the finite hard-section source derivative \(\partial_r V_K(t,r)=iV_K(t,r)P_K A(r)P_K\) on a vector in \(P_{<R}\ell^2\). Its norm difference is bounded by the same column norm times \(|r-r'|\), independently of \(K\) large enough to retain the input. Passing to the unique joint weak real limit by weak lower semicontinuity gives
\[
 \|(V(t,r)-V(t,r'))P_{<R}\|
       \le C(1+R)^2|r-r'|.
\tag{21}
\]
Consequently \(\|L_R(r)-L_R(r')\|\le C(1+R)^2|r-r'|\). The integral of the low-rank part of (18) is an operator-norm integral by this Lipschitz property.

A uniform Riemann sum of mesh at most \(R^{-5/2}\) for this low-rank integral has error \(O(R^{-1/2})\) and rank \(O_{s,t}(R^{7/2})\), by (20)–(21). Together with (19), the approximation-number definition of compact-operator singular values yields
\[
 s_j(V(t,s))\le C_{s,t} j^{-1/7}\qquad(j\ge1).
\tag{22}
\]
The constants may grow when the time duration shrinks. To obtain arbitrary polynomial decay at each fixed positive duration, split that strictly postcritical segment into \(m\) positive subintervals. Ordered composition and the product inequality \(s_{i+j-1}(AB)\le s_i(A)s_j(B)\) for compact operators give
\[
 s_{m(j-1)+1}(V(t,s))\le C_{m,s,t}j^{-m/7}.
\]
The product inequality also follows directly by approximating \(A,B\) in operator norm by ranks \(i-1,j-1\), expanding their product, and bounding the product of the two remainder norms. Since any fixed \(m\) is admissible, the singular values decrease faster than every inverse power, with constants depending on the power and the fixed interval. In particular \(V(t,s)\) belongs to all Schatten classes \({\cal S}_p\) for \(p>0\). On a crossing interval factor through a strict postcritical segment as in (17). Multiplication by the earlier bounded contraction preserves the singular-value estimates, so the same Schatten-class statement holds there. The direct sum of the two parity evolutions preserves each of these conclusions.

The compactness, norm loss and singular-value statements concern the real weak occupation-Galerkin limit after its identification with the strong lower-shift limit. The finite hard real sections are unitary on their retained spaces and converge weakly. Their norm preservation prevents strong real cutoff convergence on inputs with the strict deficit found here. The established complex-shift convergence is strong on each fixed input and has a contractive limit. The proof is for the actual one-standing-mode quartic on the short drift interval around its first threshold.

## Finite coefficient replay

Run the accompanying script with NumPy and SciPy, passing the earlier frozen-resolvent coefficient script as the named input if it is stored in a different directory. The replay verifies its SHA256 digest. At the actual conformal times 0.3317 and 0.3320, it constructs a positive trigonometric weight with zero mean product against the principal symbol using a squared Fejér kernel. Squaring the kernel improves angular localization on the very narrow positive arc near the first threshold. The smooth-time proof above can also use this choice of kernels. The replay checks the signs of the primitive at the two roots and the positivity of the shell symbol on a dense angular grid. It then computes the exact commutator row with the actual five occupation bands and compares it to (7) at occupation radii 100000, 200000 and 400000 in both parity sectors. The row remainders remain bounded across these radii in the tested angles. A separate, larger radial multiplier parameter in this last check makes its leading-symbol contribution discernible numerically. The analytic estimate (10) uses the sufficiently small parameter established by (9). The replay checks the coefficient and sign calculations for these finite instances. Compactness and the singular-value decay follow from the analytic estimates.
