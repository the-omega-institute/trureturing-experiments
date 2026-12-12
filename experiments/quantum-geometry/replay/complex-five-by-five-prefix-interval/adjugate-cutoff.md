# The quadratic cofactor residual at the complex raw Gram crossing

For a positive semidefinite Hermitian matrix on the complex five-by-five product space, impose expectation at most one on every unit product vector. For the top-five eigenvalue sum \(M_{\mathbb C}\) under the unit complex product cap, the exact bound is \(M_{\mathbb C}<143453/10000=14.3453\). At the lower trial trace \(717/50=14.34\), any hypothetical crossing at \(s=69/250\) must satisfy \(3/100000<f<2/125\). The scalar relaxation still admits \((y,f)=(8/25,1/200)\). [#3407 quadratic anchor](https://github.com/the-omega-institute/trureturing-experiments/blob/1989f8103d53adfc47b39076a81abc46e2b2eb2e/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/quadratic-fourth-minor.md)

## Proof of the inherited inequalities

1. **Pencil and crossing.** PSD truncation preserves the product cap and gives trace equal to the original top-five sum. Complex duality gives a contraction pencil in each of the three orientations. Using the coefficient marginal with the least centered squared Frobenius norm \(h_i\) gives \(y^2=4h_i/5\) and \(\Delta=h_j+h_k-2h_i\ge0\). The exact mean is \(25\mathbb E F=50a^2/3-\gamma y^2-5\Delta/6\), where \(a=3-\tau/5\) and \(\gamma=25/24\). At the trial \(143453/10000\) the trace assumption gives \(0\le a\le A=6547/50000\), \(B=42863209/150000000\) and \(h=29653/50000\). The admissible count in the hypothetical gap at \(s=69/250\) lies between \(3-A-A/s>2\) and \(3+A(1/s-1)<4\). Its rank would be three. The rank-two complements over \(\mathbb{CP}^4\) force both first Chern classes to vanish via \((2c-3b^2)^2=5b^4\), in conflict with the twist by the tautological line. Thus a crossing exists. [#3398 pencil, Chern obstruction and latitude](https://github.com/the-omega-institute/trureturing-experiments/blob/dc7bdd29616890d61faeb91184c435e915d0ebaa/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/entry-cap.md#L5)
2. **Budget and preliminary window.** The two-node identity is \(25\mathbb E F=F(w_0)+24q_F(1/6)\). Apply the reciprocal estimate \(F\ge 6 e_4/D(y)\) at the node with \(D(y)=3+7/40+(B-\gamma y^2)/(21/20)\). The condition \(0<v(y)<1/4\) holds for \(2v(y)=D(y)-3\). The reciprocal proof takes the limit from \(v(y)+\varepsilon\) at equality. Phase orthogonality gives the weights \(\rho/5,\rho,5\rho\) for the full constant term \(e_4(P(w_0)^*P(w_0))\) and the coefficients \(J_1,J_2\), with \(\rho=5/(9D(y))\). The crossing contributes \(F_4+2sR\). With \(e_4\ge sR\) and the constant reciprocal from \(v_0=9/40\), the budget first gives
   \[
   h-y\le R\le(B-\gamma y^2)/c_0,\qquad
   F_4+5\Delta/6\le L_0=B-c_0h+c_0^2/(4\gamma),
   \]
   where \(c_0=s(2+1/[9(3+2v_0)])\). The exact endpoints straddle the quadratic minimum and restrict \(y\) to \([2/25,9/20]\). Here \(R<13/25\) and \(L_0=7726613/270000000<1/25\) at the new cutoff. [#3398 reciprocal lemma](https://github.com/the-omega-institute/trureturing-experiments/blob/dc7bdd29616890d61faeb91184c435e915d0ebaa/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md#L5) · [Variable reciprocal](https://github.com/the-omega-institute/trureturing-experiments/blob/dc7bdd29616890d61faeb91184c435e915d0ebaa/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/y-dependent-reciprocal.md#L5) · [#3407 coefficient weights](https://github.com/the-omega-institute/trureturing-experiments/blob/152c9f3d73afd6ea8bf689f3785615d93ca531af/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/quadratic-fourth-minor.md#L3)
3. **Spectrum and cap.** With \(\delta=2-r_1-r_2\), the #3398 comparison vector \((1,1-d,R+d,0)\) at \(d=1/20\) gives \(F_4\ge2d(1-d-R)>L_0\) if \(\delta\ge d\). Writing \(r_3=R+\delta-f\) and bounding the squared deficits of \(r_1,r_2\) by \(\delta^2\) gives the estimate \(F_4\ge2f(R-f)+2\delta(1-R+f-\delta)\). For \(b=9/100\) and \(b\le f\le R/2\) the first term is at least \(2b(R-b)\). For \(f>R/2\), \(f\le r_3\) implies \(f-R/2\le\delta/2\). Then the first term is at least \(R^2/2-\delta^2/2\), and the deficit term absorbs the loss. This proves the cap comparison for every \(f\ge b\) before using any small-\(f\) basis assumptions. Below the cap \(W=R-f>0\), \(f<s\), \(s+r_3<1\) and \(r_1,r_2\ge1-\delta\). The SVD labels eigenvalues by occurrence and permits a repeated smallest value, since the retained diagonal block is invertible. The product inequalities \(p\ge sW\) and \(r_1r_2(s+r_3)\ge s+W\) yield \(e_4\ge sR+[1+(2-d)s]fW\) by expanding \(e_4\).
4. **First-order minors.** By the entry caps each of the first two off-diagonal masses in either group is at most \(1/4\). The group sum is at least \(H_5-q_{55}\) by the side marginals. Each weight is at least \(sW\), and the last two in each group have weight at least \(k/2=\min(s(1-\delta),W)\ge sW\). Hence the combined lower bound is \(sW+k(H_5-q_{55}-1/2)\), including when the parenthesis is negative. For the five principal minors the weights \(\alpha_i/d_i=(1/4,1/4,1,1,-3/2)\) sum to one. The coefficients \((1-\alpha_i/d_i)\) in the combination give \(5\sqrt p\,Z/2+3\sqrt{pf}(C_{11}/d_1+C_{22}/d_2)/4\). The \(f=0\) case follows from the polynomial identity by continuity. Cauchy–Schwarz and Young with \(\theta=19/20\) give the principal-minor inequality using \(p/\mathcal N\le s\), \(\mathcal N=(r_1+r_2)/16+s+r_3+9f/4\), and the entry-cap residual bound \(\|C_{11}/d_1+C_{22}/d_2\|_2^2\le\delta/[2(1-\delta)]\). The retained coefficient divided by \(k\) is at least
   \[
   \frac{25\theta s}{8}\frac{\max(s,W)}{1/8+s+W+\delta+9f/4}
   \ge\frac{N_0+\eta}{N_0+\delta+9f/4}
   \]
   since the left ratio minimizes at \(W=s\). Here \(N_0=1/8+2s\), \(\eta=1139/8000\). With \(q_{55}\le1/4\), the uncancelled penalty is at most \(\lambda[\delta+(9f/4-\eta)_+]\), \(\lambda=s/(2N_0)\). Finally \(0\le H_5-1/2\le1/4\) follows from the preliminary bounds and \(\sqrt{y^2+4\Delta/5}\le y+5\Delta\). Replacing \(k\) by \(2\min(s,W)\) costs at most \(s\delta/2\). The square-root replacement costs at most \(5s\Delta/2\). With \(W\ge h-y-f\) this proves the lower bound for \(J_1\) used in the budget below. [#3398 entry caps and weights](https://github.com/the-omega-institute/trureturing-experiments/blob/dc7bdd29616890d61faeb91184c435e915d0ebaa/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/weighted-minor-residual.md#L28)
5. **Quadratic signal and trace.** On a three-plane \(K\subset\ker Z\), the #3407 cofactor decomposition has the \(UV\) term and the quadratic adjugate term. The dimension-four to dimension-three Haar factor is \(3/5\) from symmetric coefficient-tensor restriction. Contraction bounds both Gram operators on \(K\) by \(I\), and removing one unit input costs at most one in trace, giving each trace at least \(x=(2-a-\sqrt{y^2+4\Delta/5}-f)_+\le2\). Scaling to trace \(x\) and minimizing a linear functional on the positive-contraction slice gives the extreme spectrum \((1,x-1,0)\) for \(x\in[1,2]\). Placing the second Gram's mass on the smallest weights gives overlap at least \((x-1)^2\). For \(x\le1\) use nonnegativity. The resulting signal bound including restriction is \(p[x^2+(x-1)_+^2]/20\). Since the projection onto \(K\) has centered squared norm \(6/5\), the centered coefficient marginal contributes at most \(\sqrt{3/2}\,y\) to its trace. Subtracting the \(U,V\) traces gives \(L\le3(3-a)+\sqrt{3/2}\,y-2x\) for the retained \(M\) Gram. Its operator norm is at most \(\mu=3-a+y\), so the Haar mean of \(\|M\|_F^4\) is at most \(L(L+\mu)/12\). The coarse residual coefficient \(9f/80\) follows from the singleton/pair exterior compression, whose squared norm bound is \(6\|\wedge^2M\|_F^2\), and \(\|\wedge^2M\|_F^2\le(3/8)\|M\|_F^4\). [#3407 cofactor and retained Grams](https://github.com/the-omega-institute/trureturing-experiments/blob/152c9f3d73afd6ea8bf689f3785615d93ca531af/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/quadratic-fourth-minor.md#L11)

## The norm of the quadratic adjugate coefficient

Keep the #3407 bases, with \(P(w_0)=D_4\oplus\sqrt f\), \(D_4=\operatorname{diag}(d_i)>0\), \((d_i^2)=(r_1,r_2,s,r_3)\), and \(p=\det(D_4)^2\). Denote \(T=\sum_i d_i^2\), \(\mathbf d=(d_1,d_2,d_3,d_4)^{\mathsf T}\), and \(E=\bigwedge^2 M\), where \(M\) is the upper left \(4\times4\) block of \(P(v)\). An adjugate is a signed transpose of the minor array and has the same Frobenius norm. In exterior-power coordinates the coefficient of \(z^2\) for the third minors of \(D_4+zM\) is the linear map
\[
(\mathcal L E)_{I,J}=\sum_{k\in I\cap J}\epsilon(I,J,k)d_k\,E_{I\setminus k,J\setminus k},
\]
where \(I,J\) are triples and \(\epsilon(I,J,k)\) is the product of the signs obtained by moving \(k\) first in each triple.

If \(I\ne J\), the input \(E_{I\setminus k,J\setminus k}\) has unequal pair indices, with union of size three. That union determines \(k\) uniquely and the two pairs then determine \(I,J\). The off-diagonal output rows have disjoint input supports, each with squared row norm \(\sum_{k\in I\cap J}d_k^2\le T\). Diagonal outputs use only diagonal inputs. Index each output by its omitted index \(i\). Its coefficient at the pair complementary to \(\{i,k\}\) is \(d_k\), with positive sign as \(I=J\). The squared row norm is \(T-d_i^2\). Rows \(i,j\) share exactly the pair complementary to \(\{i,j\}\), with row inner product \(d_id_j\). Thus the diagonal block has row Gram
\[
T I_4+\mathbf d\mathbf d^{\mathsf T}-2\operatorname{diag}(d_i^2).
\]
Its largest eigenvalue is \(T+\xi\), where \(\xi>0\) is the unique solution of \(\sum_i d_i^2/(\xi+2d_i^2)=1\). Indeed, the matrix inequality \(\mathbf d\mathbf d^{\mathsf T}\preceq u I_4+2\operatorname{diag}(d_i^2)\) is equivalent to \(\sum_i d_i^2/(u+2d_i^2)\le1\) for \(u\ge0\). The sum is \(2\) at zero and strictly decreases to zero.

For a simpler bound, choose \(u=\sqrt{2(s+r_3)}\). The function \(t\mapsto t/(u+2t)\) is increasing and concave on \(t\ge0\). The top two \(d_i^2\) contribute at most \(2/(u+2)\). The remaining two contribute at most \((s+r_3)/(u+s+r_3)\) by concavity. The sum of these two bounds is one. Hence
\[
\|[z^2]\operatorname{adj}(D_4+zM)\|_F^2
\le \bigl(T+\sqrt{2(s+r_3)}\bigr)\|\wedge^2 M\|_F^2.
\]
The value \(T+\xi\) also certifies a potentially sharper bound at an exact four-mode spectrum. It is the operator norm squared of the full linear map on pair-index arrays.

Let \(K\subset w_0^\perp\) be the three-plane in #3407 on which \(Z=P(v)_{55}\) vanishes. Let \(G_M\) be the Gram of the map \(v\mapsto M(v)\) on \(K\), \(L=\operatorname{tr}G_M\), \(\mu=3-a+y\), and \(x=(2-a-\sqrt{y^2+4\Delta/5}-f)_+\). The upper left 16 cofactors have the same two quadratic terms as in #3407. For the \(UV\) term, use the preceding Haar lower bound \(p[x^2+(x-1)_+^2]/12\) before the restriction factor. The positive contraction Grams of the two maps on \(K\) have trace at least \(x\). For \(1<x\le2\), the minimum overlap is \((x-1)^2\) by minimizing over trace-\(x\) positive contractions and using the extreme eigenvalues \((1,x-1,0)\). For \(x\le1\), the lower bound is zero by nonnegativity. The adjugate term obeys \(\|\wedge^2M\|_F^2\le(3/8)\|M\|_F^4\), and the Haar mean of \(\|M\|_F^4\) is \((L^2+\operatorname{tr}G_M^2)/12\). Since \(G_M\preceq\mu I\), the reverse triangle inequality and the factor \(3/5\) for restricting quadratic coefficient tensors give
\[
\boxed{
J_2\ge\left(
\sqrt{\frac{p[x^2+(x-1)_+^2]}{20}}-
\sqrt{\frac{3f}{160}\bigl(T+\sqrt{2(s+r_3)}\bigr)L(L+\mu)}
\right)_+^2.}
\]
This improves the preceding quadratic residual coefficient by the factor \((T+\sqrt{2(s+r_3)})/6\). The restriction and Haar moment apply to each quadratic with the same Hilbert-space norm. The adjugate estimate can also use \(L^2+\operatorname{tr}G_M^2\) in place of \(L(L+\mu)\) when the coefficient Gram is available.

## Substitution in the exact crossing budget

Let the trial trace be \(\tau_*\), \(A=3-\tau_*/5\), \(B=50A^2/3\), \(\gamma=25/24\), \(h=1-A-s\), and \(c_0=s(2+1/[9(3+2(9/40))])\). The preliminary #3398/#3407 bounds and the first-order estimate above give \(2/25\le y\le9/20\), \(h-y\le R\le\widehat R=\min(13/25,(B-\gamma y^2)/c_0)\), and \(0\le\delta=2-r_1-r_2<d=1/20\). The spectral defect and first-order budget suffice for all \(f\ge9/100\) and for validating the following expressions below that cap. Put \(w=h-y-f\), \(x_0=2-A-y-f\), \(t_0=5+13y/4+2f\), and
\[
\begin{split}
S_0&=sw\bigl[x_0^2+(x_0-1)^2\bigr]/20,\\
q&=(3/160)\bigl(2+s+\widehat R-f+\sqrt{2(s+\widehat R-f+d)}\bigr),\\
Q_0&=qft_0(t_0+3+y).
\end{split}
\]
Here \(T=2+s+R-f\), \(r_3=R+\delta-f\), and \(p\ge s(R-f)\ge sw\). The lower estimate for the signal under the root is \(S_0-\Delta/5\). In detail, \(x\ge(x_0-5\Delta)_+\) by the square-root bound on the stated parameter window and the convex function \(g(x)=x^2+(x-1)_+^2\) has a supporting slope \(4x_0-2\) at \(x_0>1\). The replay checks \(s(h-2/25)(4(2-A-2/25)-2)/4<1/5\).

The preceding trace estimate for \(M\) gives \(L\le3(3-a)+\sqrt{3/2}\,y-2x\le t_0+10\Delta\), and \(\mu\le 3+y\). For \(\ell\ge t_0\ge5\), the derivative of \(\sqrt{\ell(\ell+3+y)}\) is at most \(1+(3+y)/(2\ell)<3/2\). Thus the residual amplitude is bounded by \(\sqrt{Q_0}+15\sqrt{qf}\Delta\). The function \((\sqrt{S_+}-c)_+^2\) is increasing and 1-Lipschitz in \(S\) and \(2\sqrt{S_+}\)-Lipschitz in \(c\ge0\). Use \(S_0<1/32\), \(q\le(3/160)(21/5)\), and \(f\le2/125\) to obtain
\[
J_2\ge(\sqrt{S_0}-\sqrt{Q_0})_+^2-\tfrac25\Delta.
\]
In the full latitude budget the spreads have a positive coefficient \(5/6-\rho(9/20)(5s/2+2)\) after this loss and the first-order loss are charged, where \(\rho(y)=5/[9(3+7/40+(B-\gamma y^2)/(21/20))]\). The replay also certifies the positive coefficient of \(\delta\). With \(\eta=1139/8000\) and \(\lambda=s/[2(1/8+2s)]\), the necessary scalar inequality is \(E(y,f)\le0\), where
\[
\begin{aligned}
E(y,f)={}&\gamma y^2+2s(h-y)-B+2fw\\
&+\rho(y)\left[\frac{s(h-y)}5+\frac{1+(2-d)s}{5}fw+sw
+\frac{\min(s,w)(w+s)}2-\lambda(9f/4-\eta)_+
+5(\sqrt{S_0}-\sqrt{Q_0})_+^2\right].
\end{aligned}
\]
Use the quadratic term for \(f\le2/125\). For higher \(f\), or whenever dropping the quadratic term suffices, the resulting function is concave in \(f\) for fixed \(y\). On either branch its quadratic coefficient is at most \(-2+\rho(y)/2<0\), and there are downward derivative jumps where \(w=s\) or \(9f/4=\eta\). This gives the interval positivity check by testing its two endpoints in \(f\).

## Exact interval results

For \(\tau_*=717/50\) the replay proves positivity on \(f\in[0,3/100000]\) with the quadratic term in 956 rational rectangles and on \(f\in[2/125,9/100]\) by concavity with the quadratic term dropped. The spectral comparison excludes \(f\ge9/100\).

For \(\tau_*=143453/10000\), it proves positivity on \(f\in[0,1/250]\) with the quadratic term in 7773 rational rectangles and on \(f\in[1/250,9/100]\) by concavity, and excludes \(f\ge9/100\) by the spectral comparison. The starting rectangles cover the closed \(y\) window. Every bisection retains both halves, and a tile is accepted only after a strictly positive rational lower bound. In each tile use the upper \(y,f\) endpoints for \(S_0\) and the trace bound \(t_0\), the lower \(y,f\) endpoints for the factor \(q\), and the upper \(f\) endpoint for the remaining factor \(f\) in \(Q_0\). Here the use of upper endpoints gives the lower bound for \(S_0\) and the upper bound for \(t_0\). Directed integer square roots replace all radicals. The smallest accepted low-\(f\) rectangle margin at the global cutoff is \(5648068466914499136872924888417/362987414690018058240000000000000000000\). The #3398 rank-five truncation and compact feasible set therefore give the strict global cutoff. [Exact verifier](verify_adjugate_cutoff.py) · [Rational outputs](adjugate-cutoff-output.json)

At trial \(717/50\), on the scalar input \((y,f,\Delta)=(8/25,1/500,0)\), the new quadratic floor exceeds \(1/10000\) while the preceding floor is zero. At \((y,f,\Delta,\delta,R)=(8/25,1/200,0,0,h-y)\), the new scalar lower floor on \(J_2\) is zero and \(E=-521537041/126629400000\). The latter tuple is a counterexample to positivity of this scalar certificate. A bound through that point needs additional information relating the \(UV\) and adjugate terms, or a stronger constraint elsewhere in the latitude budget.

At the second input the \(UV\) term has squared norm at least \(24647192127/2500000000000\), with the \(3/5\) restriction factor included. The budget becomes positive if \(J_2>521537041/105000000000\). In the Hilbert space of quadratic cofactor coefficients on \(K\), write the terms as \(S\) and \(A_{\rm adj}\). A bound \(-\operatorname{Re}\langle S,A_{\rm adj}\rangle\le(2/3)\|S\|\|A_{\rm adj}\|\) at this input would give \(J_2\ge(5/9)\|S\|^2\ge2738576903/500000000000\) by completing the square. This gives a quantitative target for a correlation estimate at the exhibited gap.

## Replay

Run from this directory with Python 3.10 or later.

    python3 -IBS verify_adjugate_cutoff.py

The replay checks coefficient incidence, the preliminary comparison constants, and closed rational interval covers for both trace cutoffs. Its stdout matches the recorded JSON.
