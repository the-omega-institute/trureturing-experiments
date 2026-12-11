# Balanced-contraction exclusions at the inclusive threshold 19003/1000

The merged #3044 replay supplies the starting partition. R124 transfers
R116 serial 53326 from R115 parent 7365. R125 transfers the first three
closed quarter intervals in \(t\) and all four quarter intervals in each
of \(s,r\) from R115 parent 5945. This is a \(4\times3\times4\) tessellation
by whole closed leaves with disjoint interiors. The endpoint order is
\((s_-,s_+,t_-,t_+,r_-,r_+)\) on the integer grid 838860800000.

| Pass | Closed region endpoints | Leaves | Lower margin bracket on the \(10^{-12}\) grid |
| --- | --- | ---: | --- |
| R124 | 43417600000, 43443200000, 111001600000, 111052800000, 136780800000, 136806400000 | 1 | [67097504873, 67097504874] |
| R125 | 41779200000, 41881600000, 112230400000, 112384000000, 136704000000, 136806400000 | 48 | [63067849545, 63067849546] |

The R124 cell and R125 slab have a gap of \(15/8192\) in \(s\).
Every transferred leaf has an authenticated cyclic \(r,s,t,r,s,t\)
address and occurs in the ordered post-83 residual. The full closed
regions, including their boundaries, use the same coordinate trace
certificate. The partition retains 211,691 leaves.

## Premises

Assume the local reduction for a real PSD Gram on \(\mathbb R^5\otimes\mathbb R^5\) with unit cap on all real product vectors and sum of leading five raw eigenvalues at least \(19003/1000\). Use the inherited orthonormal coefficient directions in a single leading-five real pencil, with \(s^2=4-\lambda_1\), and the real collision frame
\[
 P=\operatorname{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t),\qquad W=H+K,\qquad H^T=H,\quad K^T=-K.
\]
Here \(0\le p_j\le1\) and \(0<t<r<1-t\). Use \(J=\{1,2\}\), \(i=3\), \(B=\{4,5\}\), \(E=\{i\}\cup B\), and
\[
\begin{aligned}
d&=1-t,& k&=2t-r,& h&=3/1000+3s^2,& c_0&=43/2000,\\
D&=2-p_1^2-p_2^2,& Q&=k-h-c_0,& q&=3+k-D,& C&=\langle P,W\rangle_F,\\
F&=\sqrt{dr}-\sqrt{t(1-r)}-(r-t),&
\epsilon&=F-h,& x_0&=q+\|W\|_F^2-7-h .
\end{aligned}
\]
The scalar guards are \(s>0,\ 0\le D<Q\le t,\ x_0\ge0\). The rank-two skew representation is \(K^T K=(1-\ell/2)\Pi\), where \(\Pi=UU^T,\ U^TU=I_2\) and \(0\le\ell=2-\|K\|_F^2<2\). The two-slice cap is
\[
 (x^T P y)^2+(x^T W y)^2\le \|x\|^2\|y\|^2\qquad(x,y\in\mathbb R^5).
\]
The same-frame Frobenius Gram satisfies
\[
 (3+h+c_0)I\prec\begin{pmatrix}q&C\\C&\|W\|_F^2\end{pmatrix}\preceq(4-s^2)I.
\]
Only the lower compression is needed below. The common real contraction \(L\) satisfies \(\|L\|_{\mathrm{op}}\le1\) and
\[
2H_{jk}=a_{jk}L_{jk}+a_{kj}L_{kj},\qquad a_{jk}=\sqrt{(1-p_j)(1+p_k)} .
\]
The ambient reduction and original partition are inherited. All claims below use the same physical \(P,H,K,L\).

Put \(a=L_{Bi}\), \(b=(L_{iB})^T\), \(z=(a-b)/2\), \(w=(a+b)/2\), \(w_0=\|w\|\), and \(l=L_{ii}\). Define the physical mismatch
\[
 m_b=F(2-\|a\|^2-\|b\|^2)/2+2\sqrt{dr}\,\|z\|^2,\quad
 R=\epsilon-m_b,\quad m=m_b/F.
\]
On the feasible branch, \(F\ge h>0\) and \(0\le m_b\le\epsilon\). The elementary row and column norm bounds give
\[
 |l|\le\sqrt m,\quad \|z\|^2\le m_b/(2\sqrt{dr}),\quad
 w_0^2\ge1-m,\quad V_i\le 2m .
\]
For the last bound, the two directed \(J\)–\(i\) squared norms sum to at most \(2-\|a\|^2-\|b\|^2-2l^2\le2m\). Here \(V_i,V_B\) sum the two directed off-block squared Frobenius norms on \(J\)–\(i\) and \(J\)–\(B\).

## Weighted budget and balanced contraction

For \(d_j=1-p_j^2\) put \(\rho_j=(d_j+1-p_j)/2\) and \(\gamma_j=(d_j+p_j-1)/2\). Let \(S_R,S_C\) be the weighted diagonal sums of \(I-LL^T,I-L^TL\) using \(\rho,\gamma\) respectively. Use the R120 common budget
\[
 x_0+\ell+v_B+v_i+S_R+S_C\le R,\qquad
 v_B=\mu_B V_B/2,\quad v_i=\mu_i V_i/2 .
\]
For a guarded cap \(u\ge D\), \(j_*=\sqrt{1-u}\), use
\[
\begin{aligned}
\mu_B&=(j_*\sqrt t-\sqrt{ud})(1-\sqrt t-\sqrt{ud}),\\
\mu_i&=(j_*\sqrt{1-r}-\sqrt{ur})(1-j_*\sqrt{1-r}-\sqrt{ur}).
\end{aligned}
\]
For the second factor in \(\mu_i\), the function \(p_i\sqrt{1-v}+\sqrt{rv}\) increases on \([0,r]\), by differentiation on the interior and continuity. Apply this with \(v=d_j\le u<r\). Together with the lower bound \(p_jp_i-\sqrt{d_jr}\ge j_*p_i-\sqrt{ur}\) this gives \(g_{ji}\le-\mu_i\) in the R120 weight identity. The other edge weight is the original R120 choice. The checker certifies strict positivity of both factors in both weights. All weighted defects are nonnegative since \(0\le p_j\le1\).

This budget follows from the completion formula. For \(j\ne k\), the identity is
\[
 2 H_{jk}^2 = (\rho_j+\gamma_k+g_{jk}/2)L_{jk}^2
            +(\rho_k+\gamma_j+g_{jk}/2)L_{kj}^2
            -\tfrac12\sqrt{d_jd_k}(L_{jk}-L_{kj})^2,
\quad
 g_{jk}=(\sqrt{d_jd_k}-p_jp_k)(1-\sqrt{d_jd_k}-p_jp_k).
\]
For the diagonal, \(H_{jj}^2=d_jL_{jj}^2\). The weighted row and column terms sum to \(5-q-S_R-S_C\) after accounting for the row and column defects. The \(i\)–\(B\) correction has \(g_{iB}=F\) and its combined contribution with the two skew-square subtractions is \(F-m_b\). The \(B\)–\(B\) correction has \(g_{jk}=0\). On \(J\)–\(J\), the first factor is nonpositive because \(d_1+d_2<1\) and the second is always nonnegative by Cauchy–Schwarz for \((p_j,\sqrt{d_j})\). The remaining edge corrections contribute at most \(-v_B-v_i\). Drop the remaining nonpositive skew-square terms and use \(\|H\|_F^2=5-q+h+x_0+\ell\).

Let \(n=w/w_0\) and choose a perpendicular unit \(n'\in B\). Write \(A=L_{BB}\), \(A_s=(A+A^T)/2\), \(A_a=(A-A^T)/2\), and \(M_0\ge R-\ell\). For unit \(v\in B\), the \((i,v)\) row product has the form
\[
w_0(l\langle v,n\rangle+v^T A n)+l\langle v,z\rangle-v^TAz+L_{iJ}(v^T L_{BJ})^T .
\]
The column product uses \(A^T,-z\) and the transposed \(J\)-entries. Define
\[
\begin{aligned}
B_0&=M_0\max\{(4\sqrt{\rho_i\rho_B})^{-1},(4\sqrt{\gamma_i\gamma_B})^{-1}\},\\
B_1&=\min\{M_0/(2\sqrt{\mu_B\mu_i}),\sqrt{mM_0/\mu_B}\},\\
e_s&=(B_0+B_1+\sqrt m\,\|z\|)/w_0,\qquad
e_a=(B_0+B_1+(1+\sqrt m)\|z\|)/w_0 .
\end{aligned}
\]
The absolute average and half-difference of the two defect entries are at most \(B_0\), by the PSD minors and the single budget for both weighted defects. The sum of the absolute two products via \(J\), divided by two, is at most \(\sqrt{V_BV_i}/2\) by Cauchy–Schwarz across row and column. The bounds \(v_B+v_i\le M_0\) and \(V_i\le2m\) give both bounds in \(B_1\).

In the basis \((n,n')\), averaging the squared row and column norms at \(n\) gives
\[
 w_0^2+|\langle n,z\rangle|^2+(A_s)_{nn}^2
       +(A_s)_{n'n}^2+(A_a)_{n'n}^2\le1,
\]
after omitting nonnegative terms through \(J\). In dimension two the operator norm of \(A_a\) is \(|(A_a)_{n'n}|\). Thus \(\|A_a\|_{\mathrm{op}}\le \sqrt{1-w_0^2}\le\sqrt m\). In the average of the two product identities the \(l\langle v,z\rangle\) terms cancel, leaving \(-v^T A_a z\). In their half-difference the extra terms are \(l\langle v,z\rangle-v^T A_s z\), with \(\|A_s\|_{\mathrm{op}}\le1\). These give
\[
   |l+(A_s)_{nn}|,\ |(A_s)_{n'n}|\le e_s,qquad |(A_a)_{n'n}|\le e_a .
\]
In particular the symmetric center and tail errors have a mismatch contribution of order \(m\), since \(\sqrt m\,\|z\|\le m\sqrt{F/(2\sqrt{dr})}\).

Average the squared row and column norm identities at \(n'\). The squared directed entries joining \(i\) contribute \(|z_{n'}|^2\). The internal entries contribute \(|(A_s)_{n'n}|^2+|(A_a)_{n'n}|^2+A_{n'n'}^2\). The remaining cost is at most \(M_0\max\{1/(2\rho_B),1/(2\gamma_B),1/\mu_B\}\). Consequently
\[
 A_{n'n'}^2\ge T_0=1-\|z\|^2-e_s^2-e_a^2
             -M_0\max\{1/(2\rho_B),1/(2\gamma_B),1/\mu_B\}.
\]
With \(b_0=\sqrt{td}\) and \(\Delta=\sqrt{r(1-r)}-b_0>0\), the diagonal completion gives
\[
 |\operatorname{tr}(P_E H_{EE})|\ge
 b_0\sqrt{T_0}-\Delta\sqrt m-b_0e_s .
\]
This retains the R122 square-root center debit \(\Delta\sqrt{m_b/F}\) and includes explicit errors for general common frames.

For \(c=(a_{iB}+a_{Bi})/2\), \(e=|a_{iB}-a_{Bi}|/2\), the star entries satisfy \(H_{in}\ge cw_0-e\|z\|\) and \(|H_{in'}|\le e\|z\|\). The absolute trace of the \((i,n)\) block is at most \((\sqrt d-\sqrt r)\sqrt m+\sqrt d\,e_s\). Both its singular values are at least its star entry lower bound minus half this trace bound when the difference is positive, by the two eigenvalues of a symmetric two-by-two matrix. Since \(|H_{n'n}|\le\sqrt d\,e_s\), an admissible lower bound for \(\sigma_{\min}(H_{EE})\) is
\[
g=\min\{1,\sqrt{dT_0},cw_0-e\|z\|-[(\sqrt d-\sqrt r)\sqrt m+\sqrt d\,e_s]/2\}
  -\sqrt{e^2\|z\|^2+d e_s^2}.
\]
The checker verifies \(T_0>0\) and \(0<g\le1\).


## Coordinate bound for the retained trace

Write \(y=\|H_{EJ}\|_F\), \(\tau=\operatorname{tr}(\Pi I_E)\), and \(T_J=\operatorname{tr}(P_J H_{JJ})\). Edge Cauchy–Schwarz gives \(2H_{jk}^2\le (1-p_jp_k)(L_{jk}^2+L_{kj}^2)\). Thus
\[
 y^2\le\min\{M_0\max(w_B/\mu_B,w_i/\mu_i),
   w_B M_0/\mu_B+w_i\min(m,M_0/\mu_i)\},\quad
 w_B=1-j_*\sqrt t,\quad w_i=1-j_*\sqrt{1-r}.
\]

Averaging the \(W,W^T\) contraction caps gives
\(S=I-H^2-K^TK\succeq0\) and \(\|HU\|_F^2\le\ell\).
The \(E\)-row equation \(H_{EE}U_E=(HU)_E-H_{EJ}U_J\) and
\(\|U_J\|_{\mathrm{op}}\le1\) give
\(\tau\le(\sqrt\ell+y)^2/g^2\).
For the test vector \(e_j\) the two-slice cap implies
\(We_j(We_j)^T\preceq I-p_j^2e_je_j^T\). When \(d_j>0\), factor the
positive definite right-hand side to get
\((p_j W_{jj})^2\le d_j(1-\|We_j\|^2)\). When \(d_j=0\), the cap
forces \(W_{jj}=0\). Apply the same bound to \(W^T\), average, and use
weighted Cauchy–Schwarz on \(J\) to get
\[
 |T_J|^2\le D\sum_{j\in J}S_{jj}
   = D\,[\ell+(1-\ell/2)\tau-\|H_{JJ}\|_F^2-y^2]
   \le D\,[\ell+(\sqrt\ell+y)^2/g^2-y^2].
\]
The last bracket is nondecreasing in \(y\) and \(\ell\) for
\(y,\ell\ge0\) and \(0<g\le1\).

## Exclusion and exact verification

The strict R101 fifth-value floor gives the lower compression in the
premises. Its determinant gives
\[
 |C|<\sqrt{(Q-D)(1-k-c_0+D+x_0)}.
\]
Because \(P\) is diagonal, \(C=T_J+\operatorname{tr}(P_EH_{EE})\).
The checker subtracts the covariance upper bound and coordinate trace
upper bound from the lower bound on \(|\operatorname{tr}(P_EH_{EE})|\)
to contradict the compression. It uses \(x_0\le M_0\).

At each scalar point the verifier covers \([0,Q_{\mathrm{hi}}]\) in ten equal closed deficit bands and \([0,1]\) for the fraction \(m_b/\epsilon\) in ten equal closed bands. Here \(\epsilon>0\) throughout each region. With endpoints \(f_-,f_+\), it uses \(R\le(1-f_-)\epsilon_{\rm hi}\), \(m_b\le f_+\epsilon_{\rm hi}\) and \(m\le f_+\min(\epsilon_{\rm hi}/F_{\rm lo},\epsilon_{\rm hi}/(\epsilon_{\rm hi}+h_{\rm lo}))\). It covers \(\ell\) in ten equal closed bands of \([0,(1-f_-)\epsilon_{\rm hi}]\). This makes \(M_0=(1-f_-)\epsilon_{\rm hi}-\ell_{\rm lo}\) an upper bound for \(R-\ell\). The checker verifies the derivative guards for the corner bounds on \(F\), both penalty weights and all square-root guards. It uses rational arithmetic throughout, encloses each root by integer square root on a \(10^{-12}\) grid, and checks the enclosure by squaring.

Both minima occur in band \((0,6,0)\) (zero-based order
\(D,m_b/\epsilon,\ell\)). The ambient reduction, rank-two skew branch,
R101 floor and earlier exclusions are inherited. The balanced replay
checks both new certificates using the coordinate trace bound and the
same pinned input archives as #3044. The global inclusive threshold
remains open.
