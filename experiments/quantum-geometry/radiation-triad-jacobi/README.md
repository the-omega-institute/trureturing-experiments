# Self-adjoint extensions of an isolated marked radiation triad

Retain one oriented traveling-wave triad \(k_1+k_2+k_3=0\) of noncollinear nonzero scalar waves in the cubic marked ADM radiation model. Choose a conformal reading at which the all-creation coefficient is nonzero, or use a nonzero integrated coefficient to define an autonomous cubic test. The marked scalar calculation supplies such a coefficient for some triad for every nonzero compact smooth window. [Scalar triad coefficient and nonvanishing](https://github.com/the-omega-institute/trureturing-experiments/blob/e612314e0fb857873602076b3c87a355f57f8909/experiments/quantum-geometry/marked-radiation-all-orders/README.md)

On these three traveling modes, momentum conservation allows only the monomial creating one quantum in each mode and its adjoint. Indeed the net signed count of the three momentum labels must be equal, and a cubic has three slots. Equal signed counts of zero would give an even number of slots. This is an occupation-domain test for a deliberately isolated constant generator. The free diagonal can be included with coefficient \(\nu=c(|k_1|+|k_2|+|k_3|)>0\). Setting \(\nu=0\) tests the pure cubic. Choose a mode phase so its nonzero coefficient is \(B>0\).

On the sector reached from the vacuum, the normalized states are \(e_n=|n,n,n\rangle\) for \(n\ge0\). The symmetric operator on finite sequences has the Jacobi action
\[
 (Ju)_n=a_nu_{n+1}+a_{n-1}u_{n-1}+b_nu_n,\qquad
 a_n=B(n+1)^{3/2},\quad a_{-1}=0,\quad b_n=\nu n.
\]
The off-diagonal factor is the product of three normalized occupation ladders.

For every \(\nu\ge0\) the minimal operator in this sector has deficiency indices \((1,1)\). The hard occupation cutoff \(0\le n\le N\) has two distinct subsequential strong-resolvent limits at \(\nu=0\), one for each parity of \(N\). At fixed \(\nu>0\), each parity subsequence has every self-adjoint extension as a subsequential strong-resolvent limit. Thus a choice of boundary at large occupation is required even at this finite set of spatial modes. For a positive free-energy diagonal the limit-circle classification also follows from the general power-asymptotic Jacobi results. The cutoff statements below concern the terminating occupation index at fixed \(\nu\). [Pruckner, power-asymptotic Jacobi matrices](https://arxiv.org/abs/1704.06789) · [Fischer, Burgarth and Lonigro, limit-circle boundary description](https://arxiv.org/abs/2605.21355)

## A summably varying transfer metric

For any fixed \(z\in\mathbb C\), take a solution of the Jacobi recurrence on \(n\ge1\) and normalize \(v_n=\sqrt{a_{n-1}}(u_n,u_{n-1})^{\mathsf T}\). Then
\[
 v_{n+1}=M_n(z)v_n,\qquad
 M_n(z)=\begin{pmatrix}
 t_n+z/\sqrt{a_n a_{n-1}} & -1/d_n\\
 d_n&0
 \end{pmatrix},\quad
 t_n=\frac{-b_n}{\sqrt{a_n a_{n-1}}},\qquad
 d_n=\sqrt{\frac{a_n}{a_{n-1}}}.
\]
Each matrix has determinant one. For sufficiently large \(n\), the real zero-energy transfer preserves the positive metric
\[
 G_n=\begin{pmatrix}d_n&-t_n/2\\-t_n/2&1/d_n\end{pmatrix},\qquad
 M_n(0)^{\mathsf T} G_n M_n(0)=G_n .
\]
The matrices \(G_n\) tend to the identity and \(\sum_n\|G_{n+1}-G_n\|<\infty\). In fact \(d_{n+1}-d_n=O(n^{-2})\) and \(t_{n+1}-t_n=O(n^{-3/2})\). The spectral perturbation \(z/\sqrt{a_n a_{n-1}}\) is also summable. Coercivity of \(G_n\) and the resulting multiplicative bound on \(v_n^*G_n v_n\) make \(v_n\) bounded. Consequently every tail solution is \(O(n^{-3/4})\) and is square summable. The equation on the left boundary at \(n=0\) fixes \(u_1\) given \(u_0\), leaving exactly one nonzero deficiency vector for each of \(z=i,-i\).

## Motion of the cutoff boundary

For large \(n\), \(G_n^{1/2}M_n(0)G_n^{-1/2}\) is an orientation-preserving planar rotation. Its trace is \(t_n\) and it tends to the positive quarter-turn, so take
\[
 \theta_n=\arccos(t_n/2)
  =\frac{\pi}{2}+\frac{\nu}{2B\sqrt n}+O(n^{-3/2}).
\]
With \(\Theta_n=\sum_{j=n_0}^{n-1}\theta_j\), rotate out this angle by writing \(w_n=R(-\Theta_n)G_n^{1/2}v_n\). For zero energy the \(w_n\) transfer is the identity plus a summable error, from \(G_{n+1}^{1/2}G_n^{-1/2}-I\). The product converges to an invertible real map from the initial two solution coordinates to limiting coordinates. Invertibility follows from the summable perturbations of identity and the invertible finite transfers.

The boundary condition \(u_{N+1}=0\) specifies a real line among the zero-energy tail solutions. In rotating, limiting coordinates the line is asymptotic to the span of \(R(-\Theta_{N+1})e_2\), since \(G_n\to I\) and the transfer product converges. For \(\nu=0\), all the rotation angles equal \(\pi/2\), giving two distinct parity limits for the line. If \(\nu>0\), subtract the quarter-turn at each step. The cumulative correction diverges, and its increments along either parity tend to zero while eventually remaining positive. Modulo \(\pi\), it has every projective angle as a subsequential limit on either parity. Indeed for successive large multiples of \(\pi\) added to any chosen target angle, the first parity index crossing each target overshoots by a quantity tending to zero.

## Passing the boundary condition to the resolvent

Use the maximal operator domain, consisting of square-summable \(u\) for which the Jacobi expression is square summable. For a real zero-energy tail solution \(r\) define
\[
 [r,u]_N=a_N(r_N u_{N+1}-r_{N+1}u_N).
\]
Discrete integration by parts shows that \([r,u]_N\) has a limit. Its increments are sums of products of square-summable sequences. The Jacobi limit-circle boundary parametrization assigns each nonzero real solution line the self-adjoint extension with boundary \([r,u]_\infty=0\). Two independent real solutions have a nonzero constant mutual Wronskian on the tail, so distinct lines impose distinct boundaries. [Boundary triplet, Proposition 3.10](https://arxiv.org/html/2605.21355v1)

Let \(g\) be finitely supported, and fix a nonreal \(z\). Solve \((J-z)u=g\) as a recurrence including the left row. Its solutions have the form \(u=p_g+m p_z\), where \(p_z\) is the homogeneous solution satisfying the left row with first coordinate one, and \(p_g\) is a solution with first coordinate zero. Both are \(O(n^{-3/4})\) past the support of \(g\). At a cutoff take a unit real coefficient vector \(r^{(N)}\) in a fixed real zero-energy basis with \(r^{(N)}_{N+1}=0\). Its entry \(r^{(N)}_N\ne0\), so the cutoff condition is \([r^{(N)},u]_N=0\). Along a subsequence on which that real line converges to the line of \(r\), choose the coefficient signs to make the vectors converge. For either fixed \(p_g\) or \(p_z\), the boundary pairing converges to \([r,p]_\infty\). The denominator \([r,p_z]_\infty\ne0\), since a nonreal eigenvalue would contradict self-adjointness of that extension. Therefore the coefficient \(m\) of the finite resolvent tends to the coefficient specified by the limiting boundary.

The \(O(n^{-3/4})\) tails, together with convergence and hence boundedness of the coefficients \(m\), upgrade this componentwise convergence to \(\ell^2\) convergence on finitely supported \(g\). Extend the finite matrices by a zero scalar operator on the tail, so the common self-adjoint resolvent bound \(1/|\operatorname{Im}z|\) extends the convergence to all of \(\ell^2\). Every possible subsequential boundary line was identified by the rotations above. Compactness of the real projective line excludes any other strong-resolvent limits. For \(g=e_0\), distinct real boundary lines give distinct vacuum resolvent values at the same nonreal \(z\). The two tail solutions \(p_z\) and \(p_{e_0}\) have nonzero mutual Wronskian, so a shared value would give a nonzero combination satisfying two independent boundary conditions, contrary to this Wronskian. Equivalently the vacuum resolvent is the injective fractional linear map of the real boundary line. [Vacuum resolvent parametrization](https://arxiv.org/html/2605.21355v1)

## Replay

    python3 -B ch39-radiation-triad-jacobi.py

The replay tests the normalized transfer and presents the distinct vacuum resolvent values from even and odd termination in the pure cubic. It also follows the moving boundary and recurrence with a linear free-energy diagonal. The spectral domain and the full subsequential classification follow from the analytic argument above.
