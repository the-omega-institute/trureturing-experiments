# A descent direction at fixed finite Wilson graph for the original filtered action

At the stationary \(1290\) reference, every finite graph of piecewise smooth observation paths admits a smooth determinant-one diagonal perturbation on the same split bundle which decreases the original classical \(13\)-cell action at fixed \(G_0\). It agrees with the reference connection on a neighborhood of the graph. In the reference endpoint frames every individual transport is exactly preserved. The perturbation also fixes the harmonic twists, each line Chern class and the continuous Dirac index \(+3\). The proof is analytic and the quantitative bounds have a rational replay. [Original action and budget](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md) · [Stationarity with original twists](https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md) · [Pinned negative Hessian](https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-filtered-diagonal-hessian.md)

## Action and Hessian

On \(X=\mathbb R^4/\mathbb Z^4\) use \(G_0=I-J/5\) and unit Haar measure \(dx=\sqrt5\,dV_{G_0}\). All tensor norms use \(G_0\) and sum squares across the five real line components. Let \(d_i=e_i\) for \(1\le i\le4\), \(d_5=-\sum_{i=1}^4e_i\), \(L=13\), \(N=L^2\), and \(\tau=2\pi\). The five-step identity \(DD^{\mathsf T}=G_0^{-1}\), for the matrix \(D\) with columns \(d_i\), gives \(|g|^2=\sum_{i<j}|g(d_i,d_j)|^2\) on two-forms. The original line curvatures \(f_\ell\) are constant and have squared norms \(q=(3,15,18,3,3)\), in the order \(u,v,-u-v,u,-u\) of the pinned result. A real trace-zero tuple \(b\) of global one-forms defines \(A_t=A_0-\tau i t\operatorname{diag}(b)\), with real turn curvature \(f+t\,db\). The transition functions, parallel determinant trivialization and all original twist terms are fixed if \(b\) has zero Haar mean. The line curvature increments are exact and the line bundles themselves are fixed.

For a two-form \(g\) write
\[
(T_{ij}g)(x)=\tau\int_0^{1/L}\int_0^{1/L}
 g(x+s d_i+r d_j)(d_i,d_j)\,ds\,dr .
\]
For a smooth diagonal perturbation, Abelian Stokes gives \(tT_{ij}db_\ell\) as the real angle increment of the translated square, including squares crossing a period seam. Minkowski and Haar translation invariance give \(\|T_{ij}g\|_2\le (\tau/N)\|g(d_i,d_j)\|_2\). In particular
\[
 \sum_{\ell,i<j}\|T_{ij}g_\ell\|_2^2\le \frac{\tau^2}{N^2}\|g\|_2^2.
\]
The boundary path integral of a smooth \(b_\ell\) is the same operator on \(db_\ell\). As an operator on \(b_\ell\) it also extends in \(L^2\), with norm at most \(4\tau/L\) per face, by the same translation estimate along each edge of length at most \(1/L\). Both extensions agree on \(W^{1,2}\) by density. These bounds integrate over the translated basepoint and the square or edge parameter.

Put \(p(\theta)=|N^{-1}\sum_{j=0}^{N-1}e^{ij\theta}|^2\), \(C_\ell(t)=\sum_{i<j}p(\theta_{\ell,ij}^0+tT_{ij}db_\ell)\), and \(B_\ell(t)=17+C_\ell(t)^2\). Then
\[
 E_B[A_t]=\int_X\sum_\ell B_\ell(t)|f_\ell+t db_\ell|^2\,dx,\qquad
 S_F[A_t]=(\tau^2/\sqrt5) E_B[A_t].
\]
At the reference \(C_\ell=z_\ell\) with \(z=(7,3,0,7,7)\), \(B^0_\ell=17+z_\ell^2\), and \(C'_\ell(0)=0\) by stationarity of \(p\) at the native roots. Hence \(E_B'(0)=0\), using the mean-zero exact curvature \(db\) in the first variation. The pinned Hessian is
\[
 H[b]=2\sum_\ell B^0_\ell\|db_\ell\|_2^2+
 2\sum_\ell z_\ell q_\ell\sum_{i<j}
 p''(\theta_{\ell,ij}^0)\|T_{ij}db_\ell\|_2^2 .
\]
The Laurent sum gives \(|p''|\le(N^2-1)/6=4760\). Polarize the displayed expression as a symmetric bilinear form on the curvature increments. Cauchy–Schwarz bounds its operator norm by \(2\max_\ell B^0_\ell+2\max_\ell(z_\ell q_\ell)4760\,\tau^2/N^2<732\). On the subspace with only lines 1 and 4 varying the bound is \(132+42\cdot4760\,\tau^2/N^2<412\). These bounds use \(\tau^2<40\). Thus for two perturbations in the latter subspace
\[
 |H[b]-H[a]|\le 412\,\|d(b-a)\|_2\bigl(2\|da\|_2+\|d(b-a)\|_2\bigr).
\]
The unrestricted pinned trial is \(a_1=-a_4=(dx^4-\tfrac12dx^3)\sin(\tau x^3)\) and \(a_2=a_3=a_5=0\). It has zero mean, \(\|a\|_\infty=\sqrt3<2\), \(\|\nabla a\|_\infty=\|da\|_\infty=\tau\sqrt6<16\), and \(\|da\|_2=\tau\sqrt3<11\). Here the constant tensor \(dx^3\wedge dx^4\) has squared norm 3. The pinned rational interval gives \(H[a]\le-16256.030849<-16256\). [Hessian certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/fbe472eed32833ec748b38b681cdede4dc8debe9/experiments/ch39-omega-research/replay/ch39-filtered-diagonal-hessian.json)

## Exact transport and harmonic correction

Let \(\Gamma\) be the union of the given path images, including any isolated vertices. For an empty graph take the original trial directly. Otherwise let \(M\) count parametrized edges and isolated vertices, and \(\ell_\Gamma\) be the sum of edge lengths with multiplicity. Each edge has finite length. It can be covered by at most its length divided by \(r\), plus one, closed balls of radius \(r\), by sampling at arclength multiples of \(r\). The \(3r\)-neighborhood \(\Gamma_{3r}\) is therefore covered by at most \(\ell_\Gamma/r+M\) balls of radius \(4r\). For \(0<r\le 1/20\) these radii are below the injectivity radius, which is at least \(1/(2\sqrt5)\) from \(G_0\ge I/5\). The unit Haar volume of a ball of radius \(4r\) is \(\sqrt5(\pi^2/2)(4r)^4<3000r^4\). In particular
\[
 V=|\Gamma_{3r}|\le 3000(\ell_\Gamma r^3+Mr^4).
\]
This estimate allows overlapping edges, self-intersections and seam crossings.

Use the scalar ramp in distance from \(\Gamma\), with values 0 up to \(r\), linear increase from \(r\) to \(2r\), and value 1 from \(2r\) on. Convolve by a nonnegative smooth mollifier of integral 1 supported in the open \(G_0\)-ball of radius \(r/2\). The result \(\chi_r\) is smooth, lies in \([0,1]\), vanishes for distance at most \(r/2\), equals 1 beyond \(5r/2\), and satisfies \(|d\chi_r|\le1/r\). Thus \(1-\chi_r\) is a capacity test function with squared \(L^2\) norm at most \(V\) and squared gradient norm at most \(V/r^2\). The length term of the latter is \(O(\ell_\Gamma r)\) and the isolated point term is \(O(Mr^2)\).

For any smooth mean-zero trace-zero tuple \(a\), put
\[
 c_r=\frac{\int_X\chi_r a\,dx}{\int_X\chi_r\,dx},\qquad b_r=\chi_r(a-c_r).
\]
The constant tuple \(c_r\) is the harmonic correction coefficient. The actual correction \(-\chi_r c_r\) has compact support away from the graph. For \(V\le1/2\), \(|c_r|\le\|a\|_\infty V/(1-V)\). In particular
\[
\begin{aligned}
 \|b_r-a\|_2&\le\|a\|_\infty\sqrt V+|c_r|,\\
 \|\nabla(b_r-a)\|_2&\le
 \bigl(\|\nabla a\|_\infty+r^{-1}(\|a\|_\infty+|c_r|)\bigr)\sqrt V .
\end{aligned}
\]
The same derivative estimate with \(d\) follows by the exterior product norm bound. Thus \(b_r\to a\) strongly in \(W^{1,2}\). This construction acts identically on the lines and retains their pointwise sum zero and any pair of opposite components. Its Haar mean is exactly zero. For the stated trial, \(H[b_r]\to H[a]<0\), so for small enough fixed \(r\) one obtains strict descent for all sufficiently small nonzero \(t\). At fixed \(r\) the path also converges in the smooth topology as \(t\to0\).

The connection one-form difference vanishes on a neighborhood of every observed path. Equality holds as transport between the same endpoint fibers, including open, inverse and noncontractible paths and all their compositions. The harmonic projection of the difference is zero in the reference splitting. In particular all original real-lift RH harmonic twist terms remain fixed. Arbitrary unobserved noncontractible transports can depend on the nonharmonic part of the perturbation. Diagonal Coulomb projection subtracts the exact tuple \(d\phi\) with \(d^*d\phi=d^*b_r\) and \(\phi\) of mean zero. It has the same curvature, action and closed-loop holonomies. In fixed endpoint frames Coulomb projection can multiply open transports by endpoint phases. The representative \(b_r\) itself satisfies the framed constraints. Since \(H[b_r]<0\), \(db_r\ne0\) and the descent survives on the diagonal gauge quotient.

## Quantitative example

For \(B\ge1\) distinct basepoints take all ten native square boundaries and all five straight full-period paths based at each. This includes the origin observation graph at \(B=1\) and the full \(13^4\) array at \(B=28561\). The segments before overlap removal give \(M\le45B\) and \(\ell_\Gamma\le (5+40/13)B<9B\), because \(|d_i|^2=4/5\) for all five steps. Use
\[
 r=(3{,}000{,}000B)^{-1}.
\]
Then \(V<1/2\), \(|c_r|<2\), and \(\|d(b_r-a)\|_2\le(16+4/r)\sqrt V\le5\sqrt V/r<1/2\). The last inequality follows from \(25V/r^2\le75000(9Br+45Br^2)<1/4\). The curvature estimate gives \(H[b_r]<-16256+412\cdot\tfrac12(22+\tfrac12)=-11621\).

For this example, a uniform amplitude bound follows from the boundary representation. \(\|b_r\|_\infty<4\) gives \(|T_{ij}db_{r,\ell}|<8\), since \(\tau<13/2\) and each square has perimeter less than \(4/13\). The Laurent sum gives \(|p^{(j)}|\le168^j\). With \(D=2688=2\cdot168\cdot8\), the product rule then gives \(|B_\ell^{(j)}(t)|\le100D^j\) for \(1\le j\le3\). For \(|t|\le1\), \(\|db_r\|_2<12\) and \(\|f+t db_r\|_2<19\). Differentiating the product of the weights and the squared curvature and applying Cauchy–Schwarz yields
\[
 |E_B'''(t)|\le 100\left(D^3\,19^2+3D^2\,2\cdot19\cdot12+
 3D\,2\cdot12^2\right)<10^{15}.
\]
Thus Taylor with \(E_B'(0)=0\) gives \(E_B[A_t]<1290-4000t^2\) for \(0<|t|\le10^{-11}\). The estimate holds for every placement of these \(B\) basepoints.

## Sobolev infimum, continuum observations and source restrictions

Use the affine \(W^{1,2}\) space of real diagonal differences of trace zero and harmonic mean zero on this fixed split bundle. The square-flux formula defines the weights there almost everywhere. The action is strongly continuous in that space. In detail, \(|p'|\le168\) and \(0\le C_\ell\le10\) give
\[
 \|B_\ell[b_n]-B_\ell[b]\|_2
 \le 20\cdot168\sqrt{10}\,(\tau/N)\,\|d(b_n-b)_\ell\|_2 .
\]
For \(F_\ell=f_\ell+db_\ell\), vary first the squared curvature at fixed bounded weights. The resulting difference is bounded by \(117(\|F_n\|_2+\|F\|_2)\|F_n-F\|_2\). In the remaining fixed-curvature term, the part with \(|F_\ell|\le R\) is bounded by \(R^2\sum_\ell\|B_\ell[b_n]-B_\ell[b]\|_2\). The tail is at most \(100\sum_\ell\int_{\{|F_\ell|>R\}}|F_\ell|^2\,dx\), which vanishes as \(R\to\infty\). The argument concerns strong convergence.

Mollification of a Sobolev difference preserves its trace and mean. Applying the cutoff and mean correction to each smooth approximation gives strong density of the smooth differences supported away from \(\Gamma\). The infimum over smooth connections with the specified exact transports therefore equals the infimum over the full affine Sobolev space, since the former contains this dense subset and is contained in the latter. Both are bounded below by \(17\|f\|_2^2=714\) and strictly below \(1290\). This equality leaves attainment and regularity of minimizers open. Individual graph path integrals are defined on the smooth representatives and need not extend continuously to \(W^{1,2}\). For example, the pinned uncut trial changes the origin \(34\) plaquette, although its approximants keep this plaquette exactly fixed.

If the observations instead prescribe the full transport of all ten native square loops at **every** translated basepoint, then \(B_\ell=B_\ell^0\) pointwise. The same follows on a dense set of basepoints for smooth connections by continuity. In the fixed diagonal sector the energy difference is then \(\sum_\ell B_\ell^0\|db_\ell\|_2^2\ge0\), because \(f_\ell\) is constant and \(db_\ell\) exact. Equality occurs only at \(db=0\). The observation at the origin and each fixed finite extension allow the entire translated weight family in the action to vary off the observed loops.

The descending path is off shell. Its second derivative of \(E_B[A_t]\) is strictly negative near \(t=0\), so its first derivative is nonzero there for \(t\ne0\), even with the graph constraint. The ordinary split Maxwell residual is \(|t|\|d^*db_r\|_2\), which goes to zero for fixed \(r\). Exact zero Maxwell residual in this sector forces \(db_r=0\) for a nonzero amplitude, by pairing \(d^*db_r=0\) with \(b_r\). A prescribed source, bounded curvature bandwidth or zero internal stress away from \(A_0\) would add a separate constraint. The published off-graph BPST result treats ordinary Yang–Mills energy and small residual while changing the topological sector. The earlier filtered budget example used the original action at the same value \(1290\) in an index-zero sector. [Off-graph BPST comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/5a8f4d150737c218cdb4cd2407dd8b94e19bb669/experiments/ch39-omega-research/replay/ch39-off-graph-instanton-derivation.md) · [Earlier filtered budget example](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md)

For the second question, the finite Wilson graph data together with the reference topology and flat twists cannot make this stationary \(+3\) configuration a local vacuum minimum of the original flavor action. The index is fixed by topology along the trial. The chiral kernel multiplicities and the relation to a discrete chiral operator require separate input. For the fourth question this is a negative connection direction at fixed metric. The graviton propagator, gravitational coupling and cosmological constant require a calculation in the full coupled action. The first question's unification threshold and Higgs scale, and the third question's flavor and baryon observables, are outside this derivation.

## Replay

The Python replay checks the pinned source digests, reference data and rational inequalities for the tube, Hessian and Taylor estimates. It uses the previously certified Hessian interval. The cutoff construction, transport preservation and Sobolev arguments are written proofs.

~~~sh
python3 -B ch39-filtered-diagonal-hessian.py | diff -u ch39-filtered-diagonal-hessian.json -
python3 -B ch39-filtered-exact-graph-descent.py | diff -u ch39-filtered-exact-graph-descent.json -
~~~

[Replay script](ch39-filtered-exact-graph-descent.py) · [Certificate](ch39-filtered-exact-graph-descent.json) · [Download package](../ch39-omega-math-replay.zip)
