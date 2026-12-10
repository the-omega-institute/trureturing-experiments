# Weighted pure-ray graph lifts and exact cubic radial transport

At a fixed strictly postcritical reading of the two-standing-mode marked ADM radiation polynomial, each pure-ray transverse oscillator channel supplies an incoming or outgoing maximal-domain vector. The previous fixed-radius construction gave graph lifts for sequences with squared summability weight \((1+n)^{10}\). We improve this weight to \((1+n)^2\) by allowing the reference cutoff radius to depend on the transverse index. We also solve the first-order radial comparison including its full cubic transverse quadratic. Its boundary trace space is the entire transverse Hilbert space. The remaining quartic terms of the actual polynomial have unbounded relative graph size in this comparison, as demonstrated by a sequence of compactly supported longitudinal tests with high transverse index.

[Coupled pure-ray geometry](https://github.com/the-omega-institute/trureturing-experiments/issues/2508) · [Frozen and moving channels](https://github.com/the-omega-institute/trureturing-experiments/issues/2516) · [Coupled dissipation orientation](https://github.com/the-omega-institute/trureturing-experiments/issues/2518)

## Sheared frozen expression

Use real canonical quadratures \(U=(q_1,\xi_1)\), \(x=q_2\), \(\xi=\xi_2\). Freeze a strictly postcritical reading in the neighborhood of the first principal opening. Choose either pure second-mode root \(y\) in this position chart, with \(g=p_y(y)\ne0\), and conjugate the longitudinal position wave by \(e^{iyx^2/2}\). Here \(p(y)\) is the pure longitudinal quartic evaluated at \(x=1\). The shifted momentum letter is \(\eta=D_x\). In this root gauge the actual real Weyl symbol has the exact decomposition
\[
 \begin{aligned}
 \widetilde H={}&g x^3\eta +x^2 L(U)+x R(U)\\
 &+h_2 x^2\eta^2+h_3 x\eta^3+h_4\eta^4
       +x\eta C(U)+\eta^2 D(U)+E_4(U)\\
 &+\eta S(U)+c_{11}x\eta+c_{02}\eta^2+E_2(U)
       +d_1\eta+c_0 .
 \end{aligned}
 \tag{1}
\]
The transverse polynomials \(C,D,S,E_2\) are homogeneous quadratics, and \(E_4\) is homogeneous quartic. The quadratic \(L=B+c_2\) has strictly negative-definite homogeneous part on the pure ray. The polynomial \(R=T+c_1\) includes the actual cubic transverse quadratic and its scalar linear Wick correction. All displayed scalar coefficients are real. This follows from the exact block-biquadratic structure of the quartic, the \((2,1)\) bidegree of the cubic, and the lower terms of the finite inverse heat conversion from original Wick ordering to Weyl ordering. Equation (1) includes the free quadratic and the real scalar shift of the frozen generator. From here on the transverse polynomials appearing as operators denote their transverse Weyl quantizations.

Let \(\phi_n\), \(n\ge0\), be the normalized eigenfunctions of \(L\), with eigenvalues \(\lambda_n=c_2-\beta(2n+1)\), \(\beta>0\). The linear transverse symplectic map diagonalizing its negative quadratic gives a unitary metaplectic transformation of the Hermite basis. Every fixed transverse polynomial of degree \(d\) maps this basis into a band of width at most \(d\) and has norm on \(\phi_n\) bounded by \(C(1+n)^{d/2}\).

## Actual graph lifts with transverse-dependent cutoffs

Fix an end \(\sigma x>0\), \(\sigma=\pm1\), and put \(r=|x|\). Use
\[
 \rho_n=-3/2-i\lambda_n/g,\qquad
 \psi_{n,\sigma}=-\sigma(L-\lambda_n+ig)^{-1}R\phi_n .
\]
The correction is confined to two adjacent Hermite steps on either side of \(n\), and its norm is \(O(1+n)\) by the resolvent bound and the ladder estimates. The phase and correction satisfy the exact raising-power cancellations of (1). The degree-two raising expression \(g(x^3D_x-\tfrac32 ix^2)+x^2 L\) annihilates \(r^{\rho_n}\phi_n\). Its action on \(r^{\rho_n-1}\psi_{n,\sigma}\) cancels \(xRr^{\rho_n}\phi_n\), since the former has coefficient \((L-\lambda_n+ig)\psi_{n,\sigma}\) at power \(r^{\rho_n+1}\).

Put \(N=1+n\). Choose a fixed smooth real \(\chi\), equal to zero for \(s\le1\) and equal to one for \(s\ge2\). The actual lift is
\[
 b_{n,\sigma}(x,q_1)=
 \chi(r/N)e^{iyx^2/2}r^{\rho_n}
                     \big(\phi_n(q_1)+r^{-1}\psi_{n,\sigma}(q_1)\big)
 \tag{2}
\]
on its indicated end, extended by zero elsewhere. First consider the unsheared amplitude \(u_n=r^{\rho_n}(\phi_n+r^{-1}\psi_{n,\sigma})\) without \(\chi\). On \(r\ge N\) its longitudinal derivatives and transverse polynomial actions satisfy, for each fixed derivative order \(b\) and transverse degree \(d\),
\[
 \|P_d(U)D_x^b u_n\| \le C_{b,d}N^{b+d/2}r^{-3/2-b}.
 \tag{3}
\]
In fact derivatives of the logarithmic power contribute at most \(C_b N^b r^{-b}\), and the correction contributes a further factor \(N/r\le1\). Transverse polynomial action has the stated ladder bound including the finite band of the correction. The Weyl formula for each monomial \(x^a\eta^b P_d(U)\) is a finite sum of \(x^{a-j}D_x^{b-j}P_d(U)\) with \(0\le j\le\min(a,b)\) and fixed coefficients. Its bound from (3) is
\[
 C N^{b+d/2} r^{a-b-3/2}.
\]
For the remainder in the second and third lines of (1), after factoring \(r^{-3/2}\), the possible powers include \(N^2\) from \(x^2\eta^2\), \(N^3r^{-2}\) from \(x\eta^3\), \(N^4r^{-4}\) from \(\eta^4\), \(N^2\) from \(x\eta C\), \(N^3r^{-2}\) from \(\eta^2D\), \(N^2\) from \(E_4\), and \(N^2r^{-1}\) from \(\eta S\). The remaining lower scalar and quadratic terms are smaller. All these bounds are \(O(N^2)\) for \(r\ge N\). The uncanceled action of \(xR\) on the inverse-radius correction also has bound \(CN^2r^{-3/2}\). Thus, after the two exact raising-power cancellations, the actual differential residual on the tail has transverse norm at most \(CN^2r^{-3/2}\). It gives \(L^2\) norm \(O(N)\), because \(\int_N^\infty r^{-3}\,dr=1/(2N^2)\).

The cutoff derivatives in (2) have the same graph bound. They are supported at \(N\le r\le2N\) with \(|D_x^j\chi(r/N)|\le C_j N^{-j}\). For a monomial \(x^aD_x^b P_d\) in the sheared expression with \(b\ge1\), each commutator term where exactly \(j\ge1\) derivatives hit the cutoff has transverse norm on this shell bounded by
\[
 C N^{a+d/2-j-3/2}.
\]
Indeed the longitudinal derivative on the amplitude has order \(b-j\), and (3) together with \(r\asymp N\) gives this exponent. Its \(L^2\) norm on the shell is at most \(C N^{a+d/2-j-1}\). The largest exponent is one and comes from \(gx^3D_x\), where \(a=3,d=0,j=1\). The terms \(x^2D_x^2\), \(xD_x C\), \(xD_x^3\), and \(\eta^2D\) have exponents at most zero. All lower Weyl reorderings decrease the exponent. Terms with \(b=0\) commute with \(\chi\). Therefore their sum has norm \(O(N)\).

Combining these derivative estimates with \(\|b_{n,\sigma}\|=O(N^{-1})\) from (2) proves the actual maximal graph bound
\[
 \boxed{\quad
       \|b_{n,\sigma}\|+\|H_{\max}b_{n,\sigma}\|
                         \le C(1+n).
       \quad}
 \tag{4}
\]
Here distributional inclusion in the maximal graph follows by testing the locally smooth vector and square-integrable differential action against compactly supported smooth vectors. This space is a core for the minimal graph, since finite Hermite sums approximate Schwartz functions in the Schwartz topology and smooth spatial cutoffs have the same graph convergence for a polynomial differential expression. The unitary root chirp preserves this graph identification.

Both the reference and its action have transverse Hermite support within six steps of \(n\) in the fixed \(L\)-basis, since the largest transverse degree in (1) is four. The changing radial cutoff preserves this bandwidth. At each transverse component only a bounded number of indices can contribute to a sum. Thus the finite-overlap Cauchy-Schwarz inequality and (4) imply
\[
 \left\|\sum_n a_n b_{n,\sigma}\right\|^2_{D(H_{\max})}
 \le C'\sum_n(1+n)^2 |a_n|^2 .
 \tag{5}
\]
Closedness of the maximal graph extends this map to all sequences in the displayed weighted Hilbert space. For each fixed pair of channel indices the changed cutoff in (2) equals one sufficiently far out. Their characteristic Green form therefore retains the exact value
\(\mathcal B(b_{n,\sigma},b_{m,\sigma'})=-ig\delta_{nm}\delta_{\sigma\sigma'}\)
at the same root. The different-root divided difference still gives zero because both slopes are roots of the pure quartic. The finite-band estimates (5) and graph continuity extend these forms to the weighted lifts. This proves a sharper actual sufficient trace weight. It gives an upper bound on the lifting cost for the particular construction.

## Exact first-order radial comparison including the cubic term

Consider the differential expression formed by the first line of (1),
\[
 H_{\rm tr}=g(x^3D_x-\tfrac32 ix^2)+x^2L+xR
 \tag{6}
\]
on \(x>x_0>0\) with transverse Hilbert space \(\mathcal H_\perp=L^2(\mathbb R)\). Its counterpart on the negative end is obtained by replacing \(x\) with \(|x|\) and \(R\) with \(-R\). The sign of the leading cubic differential transport remains \(g\), since the derivative and the odd cubic power change sign together.

Put \(\ell=x^{-2}/2\), with \(d\ell/dx=-x^{-3}\) and \(\ell_0=x_0^{-2}/2\). Multiplication of the wave by \(x^{3/2}\) gives the unitary from \(L^2((x_0,\infty),dx;\mathcal H_\perp)\) to \(L^2((0,\ell_0),d\ell;\mathcal H_\perp)\). In this coordinate the exact expression is
\[
 T_{\rm tr}=ig\partial_\ell+\frac{L}{2\ell}
                                  +\frac{R}{\sqrt{2\ell}}.
 \tag{7}
\]
Indeed differentiating \(x^{-3/2}v(\ell)\) in (6) cancels its scalar \(-3ig x^2/2\) term and gives \(ig\partial_\ell v\). The other two factors are ordinary multiplication by the indicated scalars.

Define
\[
 E(\ell)=\exp\big(iL\log\ell/(2g)\big).
\]
Its logarithmic motion is unitary. Since the homogeneous part of \(L\) is negative definite, its transverse classical symplectic flow is conjugate to a rotation and uniformly bounded, together with the inverse, for all logarithmic times. The scalar shift in \(L\) contributes a phase. Consequently \(E(\ell)^* R E(\ell)\) is a quadratic Weyl polynomial with uniformly bounded coefficients, including its scalar. Exact metaplectic covariance gives this fact by the transverse linear canonical transform. All fixed oscillator Schwartz seminorms of \(E(\ell)\) and \(E(\ell)^*\) have uniform bounds on Schwartz vectors, with a finite choice of input seminorms. The covariance of each transverse position and momentum letter proves the seminorm bounds.

The remaining quadratic radial equation is
\[
 C'(\ell)=\frac{i}{g\sqrt{2\ell}} E(\ell)^*RE(\ell)C(\ell),
                \qquad C(0)=1 .
 \tag{8}
\]
It has a strongly continuous family of unitaries on \(0\le\ell\le\ell_0\), differentiable on Schwartz vectors for \(\ell>0\). To justify the endpoint, use the finite-dimensional symplectic fundamental equation of the quadratic generator in (8). Its coefficient is bounded by \(C\ell^{-1/2}\), which is integrable. The integral equation and Gronwall give a unique absolutely continuous symplectic path from the identity at zero, with bounded matrices and inverses. The metaplectic lift near the identity gives its unique continuous unitary lift, extended along the path. This lift solves (8) on Schwartz vectors, as follows locally from the exact differentiations of quadratic chirps, dilations and their Fourier conjugates. The scalar coefficient of the quadratic generator is integrated as a scalar unitary phase. The lift is strongly continuous at zero and its action and inverse have uniform Schwartz seminorm bounds from their linear symplectic coefficients. These facts also follow directly by factoring each sufficiently small segment into the elementary metaplectic shears. The finite-dimensional equation has smooth coefficients for \(\ell>0\), so the lifted path is smooth on compact interior radial intervals.

Put \(U(\ell)=E(\ell)C(\ell)\), which satisfies
\[
 igU'+\left(\frac L{2\ell}+\frac R{\sqrt{2\ell}}\right)U=0 .
\]
Multiplication by \(U(\ell)\) is unitary on the radial Hilbert space. It and its inverse preserve the test space of smooth compactly supported radial functions with Schwartz transverse values, using interior smoothness. Equation (7) is conjugated there exactly to \(ig\partial_\ell\). Closure of this test space in the first-derivative graph is \(H^1_0((0,\ell_0);\mathcal H_\perp)\). This follows from ordinary smooth radial cutoff and approximation of the Hilbert values by finite transverse Hermite truncations. The adjoint has domain \(H^1((0,\ell_0);\mathcal H_\perp)\), since the distributional radial derivative must be a square-integrable Hilbert vector. Thus the maximal graph of (6) is unitarily equivalent to the entire stated first-order Sobolev space, and its minimal graph to the zero-trace subspace.

For \(b\in H^1((0,\ell_0);\mathcal H_\perp)\), the demodulated trace \(b(0)\) exists strongly in \(\mathcal H_\perp\). The estimate
\[
 \|b(0)\|^2\le (2/\ell_0)\|b\|_{L^2}^2+2\ell_0\|b'\|_{L^2}^2
\]
follows from the fundamental theorem of calculus, Cauchy-Schwarz, and averaging over the interval. Every transverse Hilbert vector occurs as this trace by taking \(b(\ell)=\chi_0(\ell)c\) with a fixed smooth cutoff equal to one near zero and zero near \(\ell_0\). This is a uniform Hilbert-to-graph lift. The boundary form is \(ig[\langle b,c\rangle]_{0}^{\ell_0}\) in the antilinear-first convention, so its infinity contribution at \(\ell=0\) is \(-ig\langle b(0),c(0)\rangle\).

The strong infinity trace can equivalently be written using only the logarithmic oscillator demodulator, because \(C(\ell)\to1\) strongly. For the comparison wave in the original root phase, it is
\[
 \lim_{\ell\downarrow0}
 E(\ell)^* x^{3/2} e^{-iyx^2/2}u(x)
                         =b(0)\in\mathcal H_\perp.
\]
In particular all square-summable transverse Hermite coefficients occur in the comparison graph with a uniform lifting bound.

The first-order expansion of (8) also recovers the fixed-index cubic correction. For each fixed \(\phi_n\), the integral equation and uniform Schwartz seminorms give
\(C(\ell)\phi_n-\phi_n=O_{\mathcal S}(\sqrt\ell)\). Substituting this estimate in the integral equation gives an \(O_{\mathcal S}(\ell)\) remainder after the first integral, by integrating \(\ell^{-1/2}O(\sqrt\ell)\). In its \(m\)-th Hermite component that first integral equals
\[
 \frac{i R_{mn}}{g\sqrt 2}
 \frac{\ell^{1/2+i(\lambda_n-\lambda_m)/(2g)}}
             {1/2+i(\lambda_n-\lambda_m)/(2g)} .
\]
After multiplication by \(E(\ell)\) and using \(\sqrt\ell=1/(\sqrt2 x)\), the correction relative to the leading phase \(\ell^{i\lambda_n/(2g)}\) is
\(-x^{-1}(L-\lambda_n+ig)^{-1}R\phi_n\). A constant phase depending on \(\lambda_n\) results from \(\log\ell=-2\log x-\log2\). Its modulus is one. Thus the exact cubic radial transport contains the leading correction of the actual fixed-index references.

## High-index obstruction to a uniform relative graph bound

The remaining terms of (1) cannot be controlled by the graph norm of (6). This is already visible on a fixed large compact longitudinal annulus. Choose \(x_0\) sufficiently large so that the homogeneous quadratic part of \(L+R/x\) is strictly negative definite for all \(x\ge x_0\). Take a nonzero smooth compactly supported radial function \(\chi_1\) in an interval inside \((0,\ell_0)\), fixed independently of \(n\). Define the comparison tests in the root gauge
\[
 v_n(x)=x^{-3/2}\chi_1(\ell)U(\ell)\phi_n .
 \tag{9}
\]
Their \(L^2\) norms are the fixed norm of \(\chi_1\), and their graph norms under (6) are uniformly bounded by its exact unitary conjugation to \(ig\partial_\ell\). The vectors have compact longitudinal support and Schwartz transverse values, so belong to the actual polynomial core in this root gauge.

On the fixed annulus write \(U=U(\ell(x))\). Equation (7) implies the exact differential relation
\[
 D_x U=Q_x U,\qquad
 Q_x=-\frac1g\left(\frac Lx+\frac R{x^2}\right).
 \tag{10}
\]
The homogeneous transverse quadratic of \(Q_x\) is definite, with a uniform strict bound on this annulus, and its sign is fixed by \(g\). All its spatial derivatives are bounded quadratic coefficients there. The metaplectic matrices of \(U\) and their inverses are bounded on this compact interval. In the original transverse Hermite basis the expectation of the homogeneous quadratic \(U^*Q_xU\) on \(\phi_n\) has magnitude at least \(c(1+n)\), uniformly in \(x\), after including its bounded scalar term for large \(n\). Indeed definiteness is preserved under the uniformly invertible linear symplectic change, and the expectation of \(q_1^2+D_{q_1}^2\) on \(\phi_n\) is bounded below by a positive multiple of \(2n+1\) by its own fixed Williamson chart.

Applying \(D_x\) four times to (9) gives leading transverse action \(Q_x^4 v_n\). Each term where a derivative hits \(Q_x\) or the scalar cutoff factors has transverse degree at most six. This follows by induction from (10), since a derivative hitting a quadratic coefficient does not add another quadratic factor. Their \(L^2\) norms are \(O((1+n)^3)\) on the fixed annulus, using the ladder estimates after the bounded metaplectic conjugation. Moreover
\[
 \langle U\phi_n,Q_x^4 U\phi_n\rangle
 =\|Q_x^2U\phi_n\|^2
 \ge |\langle U\phi_n,Q_xU\phi_n\rangle|^4
 \ge c(1+n)^4 .
\]
The first inequality follows by two applications of Cauchy-Schwarz to the normalized vector, using symmetry on Schwartz vectors. Hence the expectation of the scalar \(h_4D_x^4\) term of (1) on (9) has magnitude at least \(c'|h_4|(1+n)^4-O((1+n)^3)\). Its leading contribution has the fixed sign of \(h_4\). This scalar coefficient is nonzero for the actual coupled polynomial near the first opening. It is the coefficient of the pure fourth power of longitudinal momentum, unchanged by the root shear. Its sign can be checked directly in the actual fixed position chart. At \(x=0\) the two physical second-mode amplitudes satisfy \(A_2=d_2\xi\) and \(W_2=-3d_2\xi\). Therefore \(h_4=K_4d_2^4 f_{4X}(1,-3)\) with positive prefactor. The exact single-mode table gives \(f_Z(1,-3)=-9/32+(5/8)Z+(83/512)Z^2+(9/64)Z^3\), which lies strictly between \(-0.211\) and \(-0.210\) for \(0.1098\le Z\le0.10984\). This interval contains the first opening and the nearby example reading.

All other terms in the remainder of (1) produce transverse degree at most six on (9). For example \(\eta^3\) produces at most degree six, \(\eta^2D(U)\) at most degree six, \(x\eta C(U)\) at most degree four and \(E_4(U)\) only degree four. Weyl reordering gives smaller degree. There is therefore a constant \(c''>0\) such that, for all sufficiently large \(n\),
\[
 \|(\widetilde H^w-H_{\rm tr})v_n\|
 \ \ge \frac{|\langle v_n,(\widetilde H^w-H_{\rm tr})v_n\rangle|}
              {\|v_n\|}
 \ \ge c''(1+n)^4 .
\]
This sequence has bounded comparison graph norm. The actual remainder has no uniform relative graph bound in the exact cubic transport graph. The coercive maximal-domain problem consequently needs an estimate that handles the simultaneous growth of transverse occupation and longitudinal radius.

The standard radial-point estimates for real-principal-type scattering operators concern symbol classes and compactifications adapted to their geometric escape. For instance Nakamura and Taira's essential-self-adjointness theorem assumes asymptotically constant principal coefficients and null nontrapping in its scattering configuration, while the present quartic has growing mixed polynomial coefficients and finite-time escape. Vasy's radial source and sink estimates in scattering Sobolev spaces clarify the regularity thresholds, but an application here requires the isotropic global phase compactification and the additional transverse rescaling near the poles. The weighted lift above establishes actual graph inclusion and the comparison gives exact radial boundary transport. A characterization of the entire actual maximal-domain quotient requires control uniform in the transition region where the transverse occupation grows with longitudinal radius, and may involve further boundary data. [Nakamura and Taira, essential self-adjointness of real principal type operators](https://ahl.centre-mersenne.org/articles/10.5802/ahl.96/) · [Vasy, radial estimates for scattering operators](https://arxiv.org/abs/1712.09650)


## Exact replay

The standard-library script uses the pinned single-standing coefficient and interval arithmetic producers to verify the pure longitudinal momentum coefficient in the physical fixed chart. A finite integer exponent check covers all remaining monomials and their Weyl reorderings in (1), including the cutoff derivatives. It also checks the rational identity connecting the integrated quadratic transport and its first inverse-radius coefficient. The operator-valued trace result and the high-index expectation obstruction follow from the analytic graph argument.
