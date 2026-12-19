# Growing quadratic shifts and the zero-energy record atom

The bounded quadratic shift profiles of the actual coupled radiation sections identify a nonnegative residual energy measure. Its zero-energy atom controls an additional growing-shift regime. We prove a pointwise upper bound by this atom when the quadratic product grows but is smaller than the occupation cutoff. We also give a conditional strong convergence criterion for every diverging quadratic product, using the analyticity and contractivity of the common lower shift. These results identify an exact spectral question whose resolution would close the remaining cutoff-shift window.

[Actual analytic coupled generator](https://github.com/the-omega-institute/trureturing-experiments/blob/e7a7c0e4e949e9ef99af357225b099f3849e362d/experiments/quantum-geometry/radiation-two-standing-drift/README.md) · [All-target continuity and norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Bounded quadratic profiles](https://github.com/the-omega-institute/trureturing-experiments/blob/db3a05c74a31bbe8ff3b50544ce4ab05907964e2/experiments/quantum-geometry/radiation-cutoff-shift-profile/README.md)

## The analytic shift equation

Use the identity-extended finite sections on a compact interval of the analytic drift clock. Write \(N=M+1\), \(H_M(t)=P_M A(t)P_M/N^2\), and fix \(s<t\) and a finite Hermite vector \(x\). Let
\[
 u_M(\lambda)=\widetilde U_{\lambda/N^2,M}(t,s)x,
 \qquad y=V(t,s)x,\qquad r_M=u_M(0)-y.
\]
The actual common lower-shift maps are contractive, and the real ones are unitary. All finite complex generator actions on \(x\) are bounded uniformly in \(M\) on the compact analytic strip. The finite analytic endpoint derivative for a common shift gives
\[
 u_M'(\lambda)
   =-\frac{A_M(t-i\lambda/N^2)}{N^2}u_M(\lambda)
      +\frac{\widetilde U_{\lambda/N^2,M}(t,s)
                              A_M(s-i\lambda/N^2)x}{N^2}.
\]
Here \(A_M=P_M A P_M\). Subtract the constant self-adjoint generator \(-H_M(t)\). The uniform derivative bound \(\|A_M'(z)\|\le C N^2\), contraction bound and fixed finite-core estimate imply
\[
 u_M'=-H_M(t)u_M+f_M,\qquad
 \|f_M(\lambda)\|\le C_x\frac{\lambda+1}{N^2}.              \tag{1}
\]
This is valid for all \(\lambda\) such that \(\lambda/N^2\) is inside the established lower-shift neighborhood. In particular, for a horizon \(L_M=o(N)\),
\[
 \int_0^{L_M}\|f_M(\lambda)\|\,d\lambda=o(1).
\]
Uniform bounds hold even though the real normalized terminal Hamiltonian can have both positive and negative eigenvalues.

## A pointwise upper bound in the growing quadratic window

Suppose \(\lambda_M\to\infty\) and \(\lambda_M=o(N)\). Choose \(L_M=\sqrt{\lambda_M N}\), so \(\lambda_M/L_M\to0\), \(L_M/N\to0\). Put \(a_M=(\lambda_M L_M)^{-1/2}\), giving
\[
 a_M\lambda_M\to0,\qquad a_M(L_M-\lambda_M)\to\infty .
\]
All these numbers are positive. For brevity write \(E_M\) for the spectral resolution of \(H_M(t)\). On its negative spectral subspace \(E_M((-\infty,-a_M))\), solve (1) backwards from \(L_M\). The reversed homogeneous evolution is contractive on this subspace. Since \(\|u_M(L_M)\|\le\|x\|\), it follows that
\[
 \|E_M((-\infty,-a_M))u_M(\lambda_M)\|
 \le e^{-a_M(L_M-\lambda_M)}\|x\|
                         +\int_0^{L_M}\|f_M(\lambda)\|d\lambda=o(1).
\]
For every fixed \(b>0\), on \(E_M((b,\infty))\) solve forwards from zero to obtain the bound \(e^{-b\lambda_M}\|x\|+o(1)\). On the remaining spectral window \([-a_M,b]\) the forward multiplier norm is at most \(e^{a_M\lambda_M}=1+o(1)\) and the integrated forcing is still \(o(1)\). Thus
\[
 u_M(\lambda_M)
   =e^{-\lambda_M H_M(t)} E_M([-a_M,b])u_M(0)+o(1).          \tag{2}
\]
The error for each fixed \(b\) is in Hilbert norm.

For a fixed vector \(y\), the spectral multiplier on the right of (2) converges strongly to the identity. To verify it first take a finite Hermite test vector \(\phi\), so \(\|H_M(t)\phi\|=O_\phi(N^{-2})\). Spectral Chebyshev bounds show that the projections omitted from \([-a_M,b]\) act on \(\phi\) with norm tending to zero, because \(a_M N^2\to\infty\). On the retained spectral interval the mean value theorem gives
\[
 |e^{-\lambda_M e}-1|\le e^{a_M\lambda_M}\lambda_M|e|,
\]
so the difference on \(\phi\) again tends to zero. The multiplier has uniformly bounded operator norm, giving the result on all fixed vectors by density. In particular (2), with \(u_M(0)=y+r_M\), implies
\[
 \|u_M(\lambda_M)-y\|
 \le(1+o(1))\|E_M([-a_M,b])r_M\|+o(1).                  \tag{3}
\]

Let a subsequence of the actual terminal residual measures
\(\mu_{M,x}(B)=\|E_M(B)r_M\|^2\) converge weakly to \(\mu_x\). As previously proved, the limit is supported on \([0,C]\) and has mass \(\|x\|^2-\|y\|^2\). For all large \(M\), the interval in (3) is contained in the fixed closed interval \([-b,b]\). The upper bound in the Portmanteau theorem, followed by \(b\downarrow0\), gives along this subsequence
\[
 \boxed{\displaystyle
 \limsup_M\|u_M(\lambda_M)-V(t,s)x\|^2
                           \le\mu_x(\{0\}).}               \tag{4}
\]
The same conclusion holds for an arbitrary fixed Hilbert input \(x\). Indeed, by contractivity and unitarity the residual maps have uniform norm at most two, and the spectral projections are contractions. Along the given subsequence, for a finite Hermite approximation \(\phi\) of \(x\), the bound (3), derived for \(\phi\), also gives on \(x\) a right side with its projected residual plus \(4\|x-\phi\|\). The approximated bulk and shifted vectors contribute at most \(2\|x-\phi\|\), and the projected residual difference contributes at most \(2\|x-\phi\|\), up to the multiplier factor tending one. Take the cutoff limsup first and then the approximation limit. This proves (3) in limsup form for \(x\), which suffices for (4). Zero-padded sections differ on the fixed input by an exterior norm tending zero. Their weak convergence to \(V\) throughout the vanishing-shift regime was already established.

The bound is attained as a subsequential possibility whenever the zero atom is positive. Specifically, along any subsequence with residual measure limit \(\mu_x\), the preceding bounded-window formula gives, for each fixed integer \(k\ge1\), the limit of the squared residual norm at \(\lambda=k\) as \(\int e^{-2ke}d\mu_x(e)\). Choose a slowly increasing \(k(M)\) along this subsequence by the diagonal procedure: for each \(k\), take a cutoff threshold beyond which the fixed-\(k\) squared norm has error at most \(1/k\) and \(N\ge k^2\). Increasing the thresholds to infinity gives \(k(M)\to\infty\) and \(k(M)/N\to0\). Dominated convergence in the fixed measure then gives a growing shift whose squared residual norm tends to the zero atom. Thus at a fixed pair and input the assertion that **every** growing quadratic product with \(\lambda_M=o(N)\) yields strong convergence is equivalent to the vanishing of the zero atom in every subsequential residual measure. If the atom is positive on a subsequence, the slowly growing schedule there can be extended on other indices by any positive diverging product \(o(N)\).

## Conditional passage to arbitrary growing quadratic products

Assume at a fixed strictly interior pair \(s<t\) that the following spectral property holds for each fixed finite Hermite input \(x\): for almost every common real translation \(v\) in a neighborhood of zero, every subsequential terminal residual measure of the translated pair \((t+v,s+v)\) has zero mass at energy zero. Suppose \(\delta_M\to0\) is any positive common lower shift with \(\lambda_M=N^2\delta_M\to\infty\). We show under the stated spectral property that the shifted sections converge strongly to \(V(t,s)\) on every fixed input.

Choose \(\lambda_M^0=\min(\sqrt{\lambda_M},\sqrt N)\) for large \(M\), so that \(\lambda_M^0\to\infty\), \(\lambda_M^0=o(N)\) and \(\delta_M^0=\lambda_M^0/N^2\le\delta_M\). Formula (4) and compactness of the bounded residual measures give strong convergence at this smaller shift for almost every translated pair, on \(x\). Define the finite Hilbert-valued analytic function
\[
 F_M(z)=U_M(t+z,s+z)x.
\]
On a common small lower rectangle \(z=v-i d\), \(0\le d\le D\), it is bounded by \(\|x\|\) by actual shift contractivity, including the real top boundary. Its squared norm is subharmonic. On the horizontal line at depth \(\delta_M^0\), the values
\[
 g_M(v)=\|F_M(v-i\delta_M^0)\|^2
\]
converge to \(g(v)=\|V(t+v,s+v)x\|^2\) for almost every translation in the chosen interval. Both are uniformly bounded, so convergence also holds in \(L^1\) on that interval.

For completeness use a rectangle with horizontal sides at depths \(\delta_M^0\) and \(D\), and vertical sides at the ends of a compact translation interval \((v_-,v_+)\) on which the spectral property holds. Set \(d_M=\delta_M-\delta_M^0\ge0\), and let \(P_{d_M}\) denote the Poisson kernel of the lower half-plane with its top at depth \(\delta_M^0\). For \(d_M>0\), convolve the extended top data \(g_M\mathbf1_{(v_-,v_+)}\) with that kernel. Add the harmonic function
\[
 \|x\|^2\left(2P_{d}*\mathbf1_{\mathbb R\setminus(v_-,v_+)}(v)
                    +\frac{d}{D-\delta_M^0}\right)
\]
at separation \(d\) below the top. On the top the sum agrees with the prescribed top data in the interior. On each vertical side the convolution with the exterior has value at least \(1/2\), and on the bottom the linear term is one. The sum therefore majorizes the squared norm throughout by the subharmonic maximum principle. On each compact interior translation interval the added harmonic function is \(O(d_M)\), uniformly for sufficiently small \(d_M\). The Poisson convolution contracts \(L^1(\mathbb R)\) and is an approximate identity as \(d_M\to0\). If \(d_M=0\) one uses the top data directly. Consequently for any compact interior subinterval \(J\) one obtains
\[
 \limsup_M\int_J\|F_M(v-i\delta_M)\|^2\,dv
                   \le\int_J\|V(t+v,s+v)x\|^2\,dv.         \tag{5}
\]
The Poisson argument uses only \(L^1\) convergence at the smaller shift, with no uniform strong convergence in the translation parameter.

To convert (5) into the intended target bound, choose a short interval \(J=[-\epsilon,-\epsilon/2]\) of negative translations with \(t+v>s\). For fixed finite Hermite \(x\) the short-time source estimate, uniformly in cutoff and positive lower shift, is
\[
 \|\widetilde U_{\delta,M}(s,s+v)x-x\|\le C_x|v|.
\]
It follows by Duhamel against the constant vector \(x\) and the finite generator action bound. Exact finite shifted composition and contractivity give
\[
 \|\widetilde U_{\delta,M}(t,s)x\|
 \le\|\widetilde U_{\delta,M}(t+v,s+v)x\|+C_x|v| .
\]
Indeed extend the translated evolution from target \(t+v\) to \(t\), and compare its state with the original source by the short source segment. Average the squared inequality over \(J\), using the uniform norm bound to control the additive error by \(O_x(\epsilon)\). Apply (5), then send \(\epsilon\downarrow0\). Joint strong continuity of the actual real evolution at the pair gives
\[
 \limsup_M\|\widetilde U_{\delta_M,M}(t,s)x\|^2
                                   \le\|V(t,s)x\|^2 .
\]
The established weak convergence for every vanishing shift and this norm bound imply strong convergence. Extend by density and the contraction bounds from the finite Hermite vectors to all fixed inputs. This proves the claimed condition for any growth of the quadratic product.

The zero-energy atom is therefore a necessary remaining spectral test even at a fixed pair, and absence of atoms for almost every nearby common translation suffices for the entire intermediate cutoff-shift range. The actual atom's presence or absence remains open.

## Replay

The companion fixture checks the forward/backward stable spectral estimates for a finite inhomogeneous shift equation with growing horizons, the upper bound by a residual measure with an exact zero atom, and the one-dimensional Poisson averaging estimate for bounded analytic functions. These are finite numerical checks of the analytic steps. The actual infinite-cutoff result is the proof above.
