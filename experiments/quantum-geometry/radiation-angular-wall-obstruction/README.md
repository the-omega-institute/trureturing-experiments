# An outgoing angular multiplier has a negative hard-wall commutator

Consider the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in the fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at nonzero real coupling. Work strictly within the first postcritical regime near \(X_1\), where the parity occupation recurrence has two simple unit roots with opposite flux. The half-bandwidth is one or two. In width two there is also a nonunit reciprocal-conjugate pair. [Quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Autonomous occupation wall](https://github.com/the-omega-institute/trureturing-experiments/blob/b90a5b6188ce1cc11461768253736d0da2fe96ce/experiments/quantum-geometry/radiation-occupation-wall/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2469)

A bounded angular multiplier which is larger on the outgoing characteristic than the incoming one has a negative commutator contribution at the hard occupation wall. For any real finite Laurent angular filter with this ordering, the contribution can be computed exactly by a constant-coefficient scattering solution at the terminal boundary. If the radial multiplier has a strictly positive plateau at the terminal rows, transplanting the finite scattering edge vector into the actual radiation matrix gives a commutator expectation of negative order \(K^2\). Here \(K\) is the retained parity cutoff.

This rules out a uniform norm-only positive-commutator lower bound for this class of outgoing angular multipliers acting on all finite-cutoff vectors. Establishing estimates on the actual time-evolved states, including their outgoing boundary compactness, requires further information.

## The occupation characteristic and the interior commutator

In parity \(n=2k+\varepsilon\), \(\varepsilon\in\{0,1\}\), write the actual recurrence as
\[
 (J(t)u)_k=\sum_{j=-m}^{m}A_j(t,k)u_{k+j},
 \qquad A_{-j}(t,k)=\overline{A_j(t,k-j)},\qquad m=1\ \text{or}\ 2.
\]
Values below zero are absent. The actual quartic Wick coefficients and positive free term give
\[
 A_j(t,k)=\alpha_j(t)k^2+\beta_j(t)k+O(1)
\]
uniformly on any compact interval sufficiently close to, and strictly above, the first threshold on which the bandwidth is fixed and the extreme harmonic is nonzero. Smoothness and analyticity of the actual canonical coefficients allow such an interval. Define the principal Laurent polynomial and real angular function
\[
 P_t(\rho)=\sum_j\alpha_j(t)\rho^j,\qquad
 p_t(\theta)=P_t(e^{i\theta}),\qquad
 \alpha_{-j}=\overline{\alpha_j}.
\]
The principal angular function is \(16P_{4,t}(\cos(\theta/2),\sin(\theta/2))\) in dimensionless oscillator quadratures, where \(P_{4,t}\) is the quartic of the actual marked radiation Hamiltonian. The simple real projective directions give two simple unit roots \(\rho_o,\rho_i\), labeled by
\[
 p_t'(\theta_o)>0>p_t'(\theta_i),\qquad
 \rho_o=e^{i\theta_o},\quad \rho_i=e^{i\theta_i}.
\]
A prime denotes differentiation in the angle. With inner product antilinear in its first argument, the partial occupation probability balance has upper-edge contribution
\[
 2\operatorname{Im}\sum_{j>0,\ k\le K<k+j}
              \overline{u_k}A_j(t,k)u_{k+j}.
\]
A single branch \(c\rho^k k^{-1+i\mu}\) contributes
\(2|c|^2\operatorname{Im}\sum_{j>0}j\alpha_j\rho^j
=-p_t'(\theta)|c|^2\) in the large-edge limit. The orientation \(o\) is therefore outgoing, meaning it contributes a negative derivative of the retained mass. The other direction is incoming.

Take a real trigonometric polynomial
\[
 f_t(\theta)=\sum_{l=-d}^{d} f_l(t)e^{il\theta},\qquad
 f_{-l}=\overline{f_l}.
\]
The corresponding finite Laurent expression is \(F(t)=f_t(S)\), where \((S u)_k=u_{k+1}\) on the full integer lattice. On the physical occupation half-line we compress this expression to the available indices. For a smooth bounded radial multiplier \(a_L(k)=\chi(k/L)\), the symmetric radial-angular multiplier before adding the upper occupation wall is
\[
 A_L(t)=\tfrac12(a_L F(t)+F(t)a_L).
\]
In an interior region \(k/L=x\) belonging to a compact positive interval, a direct finite-shift expansion of the commutator gives the leading angular symbol
\[
 i[J(t),A_L(t)]\ \sim\
 L\big[x^2p_t'(\theta)\chi'(x)f_t(\theta)
          -2x p_t(\theta)\chi(x)\partial_\theta f_t(\theta)\big].
\]
More precisely, the actual matrix coefficients on such a region differ from the coefficients of this leading finite Laurent expression by \(O(1)\), for fixed \(f_t,\chi\) with bounded derivatives on the interval. Indeed the term \(i[J,a_L]\) uses \(a_L(k+j)-a_L(k)=j\chi'(x)/L+O(L^{-2})\), and \(i\sum_j j\alpha_j e^{ij\theta}=p_t'(\theta)\). The term \(i[J,F]\) uses the difference between \(k^2\) and \((k+l)^2\), giving \(-2k p_t(\theta)\partial_\theta f_t(\theta)\). The commutators of the order-\(k\) correction to the recurrence and the Taylor remainders contribute only order one, since all shifts have finite range. Symmetrization of the radial-angular product gives the same leading expression.

In particular, for an increasing radial cutoff and an angular bump centered at the outgoing ray, the interior principal expression can have the desired positive sign near that ray. The terminal compression has a different contribution, described next.

## The exact constant-coefficient terminal commutator

Freeze time at any point in the interval and suppress \(t\) in the coefficients. On the full integer lattice let
\[
 J_*=\sum_{j=-m}^m\alpha_j S^j,\qquad
 F_*=\sum_{l=-d}^d f_l S^l .
\]
Both are bounded Hermitian convolution operators, and they commute. Let \(\Pi\) denote the projection onto indices \(k\le0\), and \(Q=1-\Pi\). This constant-coefficient half-line models the fixed finite number of rows near the large upper occupation boundary. Its reflected operator is \(J_{\rm b}=\Pi J_*\Pi\), with test \(F_{\rm b}=\Pi F_*\Pi\).

Since the full Laurent operators commute, the compressed commutator is exactly
\[
 D_{\rm b}=i[J_{\rm b},F_{\rm b}]
       =i(\Pi F_*QJ_*\Pi-\Pi J_*QF_*\Pi).
\]
It is Hermitian and supported on a finite terminal block. For example all nonzero rows and columns lie in \(\{-r+1,\ldots,0\}\) with \(r=\max(m,d)\). Each of the two crossing factors acts only within its finite hopping range of the boundary.

Construct a nonzero scattering solution on the right-truncated half-line with the hard wall. In width one use
\[
 u_k=c_o\rho_o^k+c_i\rho_i^k,\quad k\le0,\qquad
 c_o=1,\quad c_i=-\rho_o/\rho_i .
\]
The full formula extends to \(u_1=0\). In width two use
\[
 u_k=\rho_o^k+c_i\rho_i^k+c_g g^k,\quad k\le0,
\]
where \(g\) is the nonunit root with \(|g|>1\) and choose
\[
 c_i=-\frac{\rho_o(\rho_o-g)}{\rho_i(\rho_i-g)},
 \qquad
 c_g=-\frac{\rho_o+c_i\rho_i}{g}.
\]
The full formula then extends to \(u_1=u_2=0\). Indeed the two wall equations are solved by eliminating the nonunit term from the row \(u_2-g u_1=0\), followed by solving \(u_1=0\). These denominators are nonzero since the roots are nonzero and distinct. Only the growing-in-positive-direction root \(g\) is retained, and it decays geometrically as \(k\to-\infty\). The other nonunit root is unnecessary in this wall solution.

Each full exponential solves the constant recurrence because \(P\) vanishes at its root. Its linear combination obeys the hard wall values in the first omitted \(m\) rows. Thus \(J_{\rm b}u=0\) pointwise on \(k\le0\). The bounded sequence \(u\) need not be in \(\ell^2\) on this half-line, but all pairings against \(D_{\rm b}\) are finite due to its support.

The two unit coefficients have equal and opposite normalized flux. To verify this, sum \(2\operatorname{Im}(\overline{u_k}(J_{\rm b}u)_k)=0\) over \(-R\le k\le0\). Interior pairs cancel exactly. The only remaining pairs cross the left edge, because the upper edge is already compressed. On a single unit branch the contribution from a shift of magnitude \(j>0\) on the left edge is \(2|c|^2\operatorname{Im}(\alpha_{-j}\rho^{-j})\) repeated \(j\) times. Its sum is \(p'(\theta)|c|^2\), the opposite orientation to the upper-edge flux.

The crossed terms of distinct unit roots vanish in the constant-coefficient boundary form. One way to see this without a division convention is to apply the discrete Green identity to two full constant-recurrence exponential solutions. Their bilinear Green pairing across an edge is independent of the edge index, since both solve the same zero-energy equation. Translation of the edge by one multiplies it by \(\overline{\rho_o}\rho_i\ne1\), so it is zero. All boundary pairings involving \(g^k\) tend to zero at the left edge by exponential decay. Taking \(R\to\infty\) in the zero-mass derivative then gives
\[
 p'(\theta_o)|c_o|^2+p'(\theta_i)|c_i|^2=0 .
\]
Write the common positive flux magnitude as
\[
 {\cal F}=p'(\theta_o)|c_o|^2
                   =|p'(\theta_i)|\,|c_i|^2>0 .
\]

We can now compute the pairing with the terminal commutator for any real Laurent multiplier \(f\). Put \(w=F_{\rm b}u\). Since \(J_{\rm b}u=0\), the exact finite-support identity yields
\[
 \langle u,D_{\rm b}u\rangle
   = \lim_{R\to\infty}i\sum_{k=-R}^{0}
          \left(\overline{u_k}(J_{\rm b} w)_k
                         -\overline{(J_{\rm b}u)_k}w_k\right).
\]
Here the pairing on the left is just the finite pairing on the edge support of \(D_{\rm b}\). By the discrete Green identity the sum on the right is
\[
 i\sum_{\substack{-R\le k\le0\\ l<-R}}
          \left(\overline{u_k}(J_*)_{kl}w_l
                     -\overline{(J_*)_{kl}u_l}\,w_k\right).
\]
All terms with both indices inside cancel by Hermitian symmetry, and the compressed upper boundary has no outside terms. On the far left, where the convolution defining \(F_{\rm b}\) sees no upper truncation, its action on the unit branches is exactly multiplication by the corresponding real \(f(\theta_j)\). The other branch contributes only a decaying term.

For a diagonal unit-root pairing at the left edge and a shift of magnitude \(j>0\), the leading contribution of the displayed Green sum is
\[
 i f(\theta)|c|^2
  \left(\alpha_{-j}\rho^{-j}
                   -\overline{\alpha_{-j}\rho^{-j}}\right)
       =2f(\theta)|c|^2\operatorname{Im}(\alpha_j\rho^j).
\]
There are \(j\) such crossing rows. Summing gives \(-p'(\theta) f(\theta)|c|^2\). Crossed unit-root contributions vanish by the same constant Green pairing identity, and the decaying branch contributes zero in the limit. Consequently the exact boundary commutator identity is
\[
 \boxed{\ \langle u,D_{\rm b}u\rangle
                   ={\cal F}\big(f(\theta_i)-f(\theta_o)\big)\ } .
\]
It holds for every real finite Laurent \(f\), irrespective of its degree, on this constant-coefficient hard-wall scattering vector.

If \(f(\theta_o)>f(\theta_i)\), the right side is strictly negative. Since \(D_{\rm b}\) is supported on its finite terminal block, one may truncate \(u\) to that block in the displayed pairing without affecting the result. This produces a nonzero finite-support vector with a negative commutator expectation. The formula also describes the sign when the filter gives equal values or favors the other direction.

A direct width-one example checks the orientation. Let \(J_*=S+S^*\), so \(p(\theta)=2\cos\theta\), \(\rho_o=-i\) with \(p'=2\) and \(\rho_i=i\) with \(p'=-2\). Choose \(c_o=c_i=1\) to get \(u_1=0\), \(u_0=2\) and \({\cal F}=2\). The filter \(f(\theta)=-\sin\theta\) has positive Laurent coefficient \(f_1=i/2\), with \(f(\theta_o)=1\) and \(f(\theta_i)=-1\). The edge commutator is a scalar on row zero,
\[
 D_{\rm b}=i(f_1\overline{\alpha_1}-\alpha_1\overline{f_1})=-1 .
\]
Its pairing is \(-4=2(-1-1)\), agreeing with the general sign formula.

In width two, an additional direct calculation for a filter of degree one exhibits the size of the obstruction. Between the last two retained rows and first two omitted rows, the crossing matrices are
\[
 \Pi J_*Q=\begin{pmatrix}\alpha_2&0\\\alpha_1&\alpha_2\end{pmatrix},
 \qquad \Pi F_*Q=\begin{pmatrix}0&0\\ f_1&0\end{pmatrix}.
\]
On these two rows the resulting \(D_{\rm b}\) is
\[
 i\begin{pmatrix}
 0&-\alpha_2\overline{f_1}\\
 f_1\overline{\alpha_2}&f_1\overline{\alpha_1}-\alpha_1\overline{f_1}
 \end{pmatrix}.
\]
Its determinant is \(-|\alpha_2 f_1|^2<0\) when \(f_1\ne0\). The general scattering identity avoids any restriction to such a degree-one filter.

## Consequence for the actual finite radiation matrices

Fix a time \(t_0\) in the chosen compact postcritical interval. Use the actual parity cutoff \(P_K\) onto \(0,\ldots,K\), and \(J_K=P_KJ(t_0)P_K\). For a bounded real radial multiplier \(a_K(k)\), define the finite Hermitian multiplier
\[
 A_K=P_K\,\tfrac12(a_K F(t_0)+F(t_0)a_K)\,P_K .
\]
Assume the radial multiplier tends to a strictly positive constant \(a_*>0\) on every fixed-width terminal strip, meaning \(a_K(K-r)\to a_*\) for each fixed nonnegative integer \(r\). This includes a radial cutoff with a positive constant plateau at the wall, and a scaled smooth radial multiplier whose value at the limiting wall coordinate is positive.

On terminal strips of fixed width the actual radiation entries satisfy
\[
 K^{-2}A_j(t_0,K-r)\longrightarrow\alpha_j(t_0)
\]
for each fixed \(r,j\), by their exact quartic occupation expansion. The entries of the symmetrized angular multiplier on those strips converge to \(a_* f_l(t_0)\). Thus, after translating the right edge \(K\) to zero, the finite matrices converge locally to the constant-coefficient compressed operators used above. A finite-support test vector requires only finitely many neighboring rows for the commutator of two finite-range matrices. Therefore for any fixed edge-supported vector \(x\), transplanting it to the rows ending at \(K\) as \(x_K\) gives
\[
 K^{-2}\langle x_K,i[J_K,A_K]x_K\rangle
                     \longrightarrow a_*\langle x,D_{\rm b}x\rangle .
\]
The lower occupation boundary \(k=0\) is eventually outside these rows. This argument uses the actual coefficients of the radiation matrix and its hard upper compression.

Suppose \(f_{t_0}(\theta_o(t_0))>f_{t_0}(\theta_i(t_0))\). Choose \(x\) to be the terminal restriction of the scattering vector above, and normalize it to unit norm. Its finite pairing with \(D_{\rm b}\) is strictly negative. Hence there exists \(c>0\) such that for all sufficiently large \(K\),
\[
 \langle x_K,i[J_K,A_K]x_K\rangle\le -cK^2 .
\]
If the test is a smooth time-dependent radial-angular multiplier with \(\|\partial_t A_K(t_0)\|=o(K^2)\), this term does not alter the negative leading bound for the total Heisenberg derivative \(\partial_t A_K+i[J_K,A_K]\). In particular this applies to bounded smooth-time coefficient filters and radial factors with uniformly bounded time derivatives.

It follows that there is no uniform lower bound
\[
 \partial_t A_K+i[J_K,A_K]\ \ge\ -C\,1
\]
on the complete finite-section Hilbert spaces for this class of multipliers when the radial plateau is positive and the outgoing angular value is strictly larger than the incoming one. A proposed lower bound by a nonnegative outgoing shell term minus a uniform Hilbert norm term would imply the displayed lower bound, and is excluded as well.

The negative vector is supported on the finite terminal strip. The result does not estimate how much probability occupies that strip along the actual evolving Galerkin states. A radial test that vanishes near the wall, or a bound using additional information about the terminal amplitudes, has different hypotheses. The present obstruction concerns exactly the bounded finite-Laurent outgoing angular multiplier with a positive terminal radial plateau. Proving time compactness of the outgoing dynamic boundary quantities and the shell saturation needed for the quadratic norm-flux reconstruction remains open. [Dynamic hard wall relation](https://github.com/the-omega-institute/trureturing-experiments/issues/2465) · [Conditional shell flux reconstruction](https://github.com/the-omega-institute/trureturing-experiments/issues/2467)

## Replay

Run `python3 ch39-radiation-angular-wall-obstruction.py` with mpmath and NumPy. The optional argument selects the pinned dynamic-boundary replay. The fixture uses the genuine radiation Wick principal coefficients at $N_{\rm wave}=1$, canonical coupling factor $1/2$, and $t=0.3335$. The code constructs the two crossing matrices and checks the hard-wall cancellation and equal-flux conditions on the scattering vector. For the angular filters $f(\theta)=\cos(d(\theta-\theta_o))$ with $d=1,2,3,5$, the four edge expectations are negative and agree with the flux formula to absolute error below $10^{-12}$. The separate width-one fixture gives the exact sign $-4$. The analytical local coefficient limit establishes the negative order-$K^2$ estimate for the varying occupation recurrence.
