# A quadratic fourth-minor bound for the complex raw Gram problem

Use the rank-five truncation, contraction pencil \(P\), minimum-spread choice of coefficient slot, and crossing notation of the landed experiment. Define \(J_j\) to be the sum over all fourth minors of the mean square of the coefficient of \(z^j\) in \(P(w_0)+zP(v)\), where \(v\) is Haar unit in \(w_0^\perp\) in \(\mathbb C^5\). In particular \(J_1=J\) in #3398. The two-node latitude identity and phase averaging give
\[
 B-\gamma y^2-\tfrac56\Delta\ \ge\
 F_4+(2+\rho/5)sR+\rho J_1+5\rho J_2,\qquad
 \rho(y)=\tfrac{5}{9D(y)}.
\]
Here \(A=3-\tau_{\rm trial}/5\), \(B=(50/3)A^2\), \(\gamma=25/24\), and \(D(y)=3+7/40+(B-\gamma y^2)/(21/20)\). The weight of \(J_2\) is \(24(6/D)(1/6)^2(5/6)^2=5\rho\). [Landed #3398 proof at dc7bdd29616890d61faeb91184c435e915d0ebaa](https://github.com/the-omega-institute/trureturing-experiments/blob/dc7bdd29616890d61faeb91184c435e915d0ebaa/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/weighted-minor-residual.md)

## Quadratic coefficient inequality

In crossing bases let \(P(w_0)=D_4\oplus\sqrt f\), with \(D_4=\operatorname{diag}(\sqrt{r_1},\sqrt{r_2},\sqrt{s},\sqrt{r_3})\) invertible and \(f=r_4\) the smallest squared singular value. Set \(p=\det(D_4)^2=r_1r_2s r_3\). Write
\[
 C(v)=P(v)=
 \begin{pmatrix}M(v)&U(v)\\ V(v)&Z(v)\end{pmatrix}.
\]
Here \(U\) is a column, \(V\) is a row, and \(Z=C_{55}\). Take the three-dimensional complex subspace \(K=\ker Z\) in the four-dimensional coefficient space. If \(Z\) vanishes identically, take any such subspace. Let \(n\) be a unit vector orthogonal to \(K\).

Each holomorphic quadratic restricted to \(K\) loses only symmetric coefficient-tensor coordinates. The Haar square of a holomorphic quadratic in complex dimension \(d\) is \(2/[d(d+1)]\) times the squared norm of its symmetric coefficient tensor. This follows by the two Haar second pairings. Consequently \(J_2\) bounds \(3/5\) times the \(K\)-Haar sum for any subset of the minors. Use the 16 cofactors obtained by deleting a row and a column from indices \(1,\dots,4\).

For \(v\) in \(K\), set \(D_z=D_4+zM\). The determinant is \(\sqrt f\det D_z-z^2 V\operatorname{adj}(D_z)U\). Differentiating with respect to the entries of \(D_z\) identifies the 16 cofactor coefficients of degree two, considered as a matrix up to transposition, as
\[
 \det D_4\, D_4^{-1/2}
      \big[u\,v'-(v'u) I_4\big]D_4^{-1/2}
       +\sqrt f\, [z^2]\operatorname{adj}(D_4+zM),
 \qquad u=D_4^{-1/2}U,\quad v'=V D_4^{-1/2}.
\]
Transposition and the cofactor signs preserve the squared norm. The squared Frobenius norm inside the brackets is
\(\|u\|^2\|v'\|^2+2|v'u|^2\). Each diagonal entry of \(D_4\) is at most one. Thus the first summand has squared norm at least \(p\|U\|^2\|V\|^2\). The other summand has Frobenius norm at most \(6\sqrt f\) for each unit \(v\). Indeed the quadratic coefficient of \(\bigwedge^3(D_4+zM)\) is the alternating compression of the three tensor terms with one \(D_4\) and two \(M\). Each term has operator norm at most one by contraction, and \(\dim\bigwedge^3\mathbb C^4=4\).

Write \(L_U,L_V\) for the positive Gram operators on \(K\) of the complex-linear maps \(v\mapsto U(v)\) and \(v\mapsto V(v)^{\mathsf T}\). These operators satisfy \(0\preceq L_U,L_V\preceq I\). The full row and column masses at index 5 are each at least \(H_5=(3-a-\sqrt{y^2+4\Delta/5}-f)/4\) in the landed proof. The trace on \(K\) retains the full input trace of each row or column map minus its squared norm at \(n\), which is at most one. The \(Z\) components vanish on \(K\), so both Gram traces are at least
\[
 x=\max(0,4H_5-1)=\max(0,2-a-\sqrt{y^2+4\Delta/5}-f).
\]
If a crossing follows a stronger trace estimate, one can use the actual Gram traces. The Haar identity in complex dimension three gives
\[
 \mathbb E_K\|U\|^2\|V\|^2
 =\frac{\operatorname{tr}L_U\operatorname{tr}L_V+\operatorname{tr}(L_UL_V)}{12}
 \ \ge\ \frac{x^2+(2x-3)_+}{12}.
\]
The overlap inequality follows from the nonnegative traces of \(L_UL_V\) and \((I-L_U)(I-L_V)\). Applying the reverse triangle inequality in \(L^2(K)\), including the restriction factor, gives
\[
 \boxed{\displaystyle
 J_2\ \ge\
 \left(\sqrt{\frac{p[x^2+(2x-3)_+]}{20}}
             -\sqrt{\frac{108f}{5}}\right)_+^2.}
\]
One may replace \(p\) by \(s(R-f)\) when \(R\ge f\). For \(\delta=2-r_1-r_2\), \(r_1r_2\ge1-\delta\) and \((1-\delta)r_3=R-f+\delta(1-r_3)\ge R-f\).

## An inadmissible scalar crossing

For the trial \(\tau_{\rm trial}=717/50\), take \(y=5/16\), \(a=A=33/250\), \(\Delta=f=\delta=0\), and \(\alpha=1-A-y=1111/2000\). The scalar relaxation permits \(R=\alpha-s\), \(q_{51}=q_{52}=q_{15}=q_{25}=1/4\), \(q_{55}=\alpha/4\), and the other row-5 and column-5 coordinates zero. Here \(q_{ij}=\mathbb E|C_{ij}|^2\) on the four-dimensional coefficient space. The row and column maps are contractions. Each linear form at an entry with \(q_{ij}=1/4\) has squared coefficient norm one. In the corresponding output covariance, the positive matrix \(I-TT^*\) has a zero diagonal there, forcing every other entry of that row and column of \(I-TT^*\) to vanish. Thus the two unit linear forms in each map are orthogonal to each other and to \(Z\). The two Gram operators restricted to \(K\) are rank-two projections. Their traces are two and their overlap has trace at least one. The quadratic bound therefore gives \(J_2\ge sR/4\).

The row and column entries give \(J_1\ge sR+\alpha^2/4\) by the ten minors in #3398 at \(f=\delta=0\). At the symmetric split \(s=\alpha/2=1111/4000\), the bound on \(J_2\) is \(1234321/64000000\), above the required \(8152247572453/1075200000000000\). The budget excess is at least \(12584345227547/1298506656000000>0\). At the landed split \(s=69/250\), the bound is \(38571/2000000\) and the excess is at least \(12574778402279/1298506656000000>0\). Both exact tuples are impossible for a tensor under the full cap at this trial.

## Every crossing with \(0\le f\le1/500000\) at the trial cutoff

Keep \(s=69/250\), set \(h=1-A-s\), \(f_*=1/500000\), and assume the truncated trace is at least \(717/50\). The rank-three crossing inequalities and reciprocal argument used in #3398 hold with this \(A\). Using \(v_0=9/40\) for the preliminary constant, set \(c_0=s(2+1/[9(3+2v_0)])\). The preliminary budget implies
\[
 \gamma y^2+c_0(h-y)\le B,\qquad
 F_4+\tfrac56\Delta\le L_0=B-c_0h+\frac{c_0^2}{4\gamma}.
\]
The first inequality restricts \(y\) to \([2/25,9/20]\) by endpoint comparisons on either side of the quadratic minimum. In this window \(R\ge h-y\), \(R<13/25\) and \(L_0<1/25\). With \(d=1/20\), the #3398 comparison vector \((1,1-d,R+d,0)\) would give \(F_4\ge 2d(1-d-R)>L_0\) for \(\delta\ge d\). Using the actual \(\delta\) in the same comparison gives \(F_4\ge2\delta(1-R-\delta)\). These inequalities and \(f\le f_*\) separate \(r_1,r_2,s,r_3\) from \(f\), and give \(s+r_3<1\).

In this window the residual term in the quadratic estimate admits a smaller norm bound. Write \(W=\bigwedge^2 M\). The coefficient \([z^2]\bigwedge^3(D_4+zM)\) is the linear image of \(W\) with entries \(\sum_{i\in I\cap J}\pm(D_4)_{ii}W_{I\setminus i,J\setminus i}\) for triples \(I,J\). A fixed entry of \(W\) appears for at most two choices of \(i\). Cauchy–Schwarz therefore bounds the squared Frobenius norm by \(2(2+R_{\max}+\delta_{\max})\|W\|_F^2\), where \(R_{\max}=13/25\) and \(\delta_{\max}=1/20\). This uses \(r_1,r_2\le1\) and \(\max(s,r_3)\le R_{\max}+\delta_{\max}\).

Put \(L=3+9/20\). The coefficient marginal gives \(\|C(v)\|_F^2\le L\) for any unit direction. Thus \(\|M\|_F^2\le L\) and \(\|W\|_F^2\le(3L/8)\|M\|_F^2\), by Cauchy–Schwarz on the four squared singular values. The two off-diagonal blocks have mean squared norm sum at least \(2x/3\) on \(K\). The elementary bounds above give \(x>7/6\), using \(\sqrt{y^2+4\Delta/5}\le y+5\Delta\) and \(\Delta\le6L_0/5\). Hence the mean of \(\|M\|_F^2\) is at most \(L-7/9\). Including the restriction factor \(3/5\), the squared residual in the quadratic estimate is bounded by
\[
 f\frac35\,2(2+R_{\max}+\delta_{\max})\frac{3L}{8}(L-7/9)<11f .
\]

For a first-order estimate, let \(w=\min(s,R-f)\) and \(w'=\min(s(1-\delta),R-f)\). In each off-diagonal group of four of the ten minors, all coefficients have squared weight at least \(s(R-f)\). The two positions \(3,4\) have weights at least \(w'\ge s(R-f)\). In each group the first two entries have mass at most \(1/2\). Thus both groups together contribute at least \(s(R-f)+2w'(H_5-q_{55}-1/2)\). For the two principal minors, the shared term \(C_{55}\) has squared norm at least \((s+R-f)q_{55}\) and at most \((s+r_3)/4\le1/4\). The latter uses \(q_{55}\le1/4\). By the entry caps, the squared residual summed over the pair is at most \(f(1+\sqrt{2\delta})^2/2\le f\). Keeping the shared squared norm and bounding the cross term costs at most \(\sqrt f\). Because \(s+R-f\ge2w'\), summing gives
\[
 J_1\ge s(R-f)+2w'(H_5-1/2)-\sqrt f.
\]
Replacing \(w'\) by \(w\) loses at most \(s\delta/2\), by \(0\le w-w'\le s\delta\) and \(H_5-1/2\le1/4\). In the window \(\sqrt{y^2+4\Delta/5}\le y+5\Delta\) and \(1-A-y-f_*-5\Delta>0\) since \(\Delta\le6L_0/5\). Using these inequalities and \(R\ge h-y\) yields
\[
 J_1\ge s(h-y-f_*)+
       \tfrac12\min(s,h-y-f_*)(1-A-y-f_*)
       -\sqrt{f_*}-\tfrac{s}{2}\delta-\tfrac{5s}{2}\Delta.
\]

For the quadratic estimate put \(x_*=2-A-y-f_*\), \(p_*=s(h-y-f_*)\), \(t_*=p_*[x_*^2+(2x_*-3)_+]/20\), and \(b_*=4690416/10^9>\sqrt{11f_*}\). Use \(x\ge \max(0,x_*-5\Delta)\) and \(p\ge p_*\). The convex function \(g(x)=x^2+(2x-3)_+\) on \(x\ge0\) has a subgradient at \(x_*\) between zero and \(2x_*+2\). Hence the argument of the signal square root is at least \(t_*-\Delta/5\). The coefficient check uses \(p_*(2x_*+2)/4<1/5\) over the whole window. The map \(\phi(t)=(\sqrt{\max(0,t)}-b_*)_+^2\) is increasing and 1-Lipschitz, as its slope for \(t>b_*^2\) is \(1-b_*/\sqrt t\) and it is zero below that threshold. It follows that
\[
 J_2\ge \phi(t_*)-\Delta/5.
\]
On the active box \(y\in[31/100,63/200]\), \(\Delta\le1/1000\), the exact floor is \(5328854691919643431/625000000000000000000>17/2000\).

In the total budget the remaining coefficients of \(\delta\) and \(\Delta\) are positive after using \(F_4\ge2\delta(1-R-\delta)\). Lower bounds are \(2(1-13/25-1/20)-\rho(9/20)s/2\) and \(5/6-\rho(9/20)(5s/2+1)\), respectively. Dropping them leaves the necessary nonpositive excess
\[
 \gamma y^2+2s(h-y)-B+
 \rho(y)\left[
 \frac{s(h-y)}5+s(h-y-f_*)+
 \frac{\min(s,h-y-f_*)(1-A-y-f_*)}{2}
 -\sqrt{f_*}+5\phi(t_*)\right].
\]
The replay checks 3700 closed intervals of width \(1/10000\). It takes \(\gamma y^2\) and \(\rho(y)\) at the left endpoint and the other decreasing terms at the right, verifying the bracket's positivity. It bounds the square root of \(t_*\) from above by a rational with denominator \(10^9\) to lower-bound \(\phi(t_*)\). The minimum lower bound is \(718670314915629079/63081202312500000000000>0\) on \([3389/10000,339/1000]\). Therefore every crossing at the stated threshold in the chosen pencil for a hypothetical trace \(\tau\ge717/50\) must have \(f>1/500000\). The full \(14.34\) upper cutoff remains open on this larger-\(f\) domain.

The arithmetic replay uses Python's standard-library fractions. Run it from this directory with the following command.

    python3 -IBS verify_quadratic.py

[Verifier](verify_quadratic.py) · [Exact output](quadratic-minor-output.json)
