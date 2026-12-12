# A strict complex product-cap bound at 14.334

Let \(M_{\mathbb C}\) be the maximum sum of the five largest eigenvalues of a Hermitian positive semidefinite operator on \(\mathbb C^5\otimes\mathbb C^5\) whose expectation on each unit complex product is at most one. Then
\[
12\le M_{\mathbb C}<7167/500=14.334 .
\]
The value \(12\) is attained by the skew-mode example. A product basis bounds the trace of every feasible operator by 25. The feasible set is compact and the objective is continuous, so excluding the trial value and all larger values gives a strict bound. [Skew-mode witness](README.md#a-feasible-gram-attaining-12)

Assume a value at least the trial. Three marked singular-square crossings of the same least-spread pencil impose a common latitude budget. The inequalities below exclude the exterior of a closed residual box, then split that box at a slack threshold. A cofactor evaluation in the direction of the bottom entry supplies the additional positive contribution needed on its low-slack side. [Earlier crossing and latitude arguments](residual-gram-crossing.md) · [Corrected third-moment estimate at 14.335](residual-gram-crossing-14335.md)

## Gram, orientation and crossing assumptions

The input is Hermitian PSD on \(\mathbb C^5\otimes\mathbb C^5\) with expectation at most one on every unit complex product. The hypothetical top-five eigenvalue sum is at least \(7167/500\). The positive spectral tail can be removed in PSD order, preserving the cap. The retained Gram has rank at most five and trace \(\tau\) equal to the objective. Factor it into five vectorized matrix modes, padding with zero modes as necessary. The product cap and complex Euclidean duality give \(|x^{\mathsf T}P(w)v|\le\|x\|\|w\|\|v\|\). Here \(x\) ranges over the conjugates of the original left inputs, which is the entire complex space. Permuting the three tensor indices therefore gives contraction pencils for all three coefficient choices.

Write \(m=\tau/5=3-a\) and \(h_i=\|H_i-mI\|_F^2\), where the three Hermitian marginal Grams \(H_i\) are the single-index Grams of the same mode tensor. Their traces are \(\tau\). For Haar \(w\) in orientation \(i\), let \(X=P(w)^*P(w)\), \(T=\operatorname{tr}X\), \(D_X=\operatorname{tr}(X-X^2)\), \(F=2e_2(X)-4T+6\). The two fourth moment pairings on the coefficient sphere give \(30\mathbb E T^2=\tau^2+\operatorname{tr}H_i^2\) and \(30\mathbb E\operatorname{tr}X^2=\operatorname{tr}H_j^2+\operatorname{tr}H_k^2\). Hence
\[
\mathbb E T=m,\qquad
30\mathbb E D_X=30a-10a^2-h_j-h_k,\qquad
30\mathbb E F=20a^2+h_i-h_j-h_k.
\]
The spectral cube \([0,1]^5\) gives \(D_X\ge0\) and \(F\ge2e_4-4e_5\ge0\) by Boolean vertex interpolation. Thus \(0\le a\le A=333/2500\), \(\mathbb E D_X\le a\), and the sum of the two other orientations' nonnegative \(F\) expectations gives \(h_i\le20a^2\).

Select a coefficient slot minimizing \(h_i\) once, allowing any minimizer under ties. Put \(y^2=4h_i/5\), \(\Delta=h_j+h_k-2h_i\ge0\), \(\gamma=25/24\), and \(B=50A^2/3=36963/125000\). Pairing each centered marginal with a centered rank-one projector gives \(|T-(3-a)|\le y\le4a\) and the side Rayleigh lower bound \(3-a-\sqrt{y^2+4\Delta/5}\). This yields \(25\mathbb E F=50a^2/3-\gamma y^2-5\Delta/6\).

At a level \(0<t<1/2\), a gap gives a constant count \(N\) of squared singular values greater than \(t\). Since \(|\lambda-\mathbf1_{\lambda>t}|\le\lambda(1-\lambda)/t\), averaging gives \(3-A-A/t\le N\le3-A+A/t\). A rank-three gap is impossible over \(\mathbb{CP}^4\). In fact the continuous right and left spectral bundles \(E_R,E_L\) obey \(E_L\simeq L\otimes E_R\) via the complex linear pencil, where \(L\) is the tautological line. A rank-two complement has Chern class \(1+bu+cu^2\), \(u=c_1(L)\). Its inverse is the rank-three class, so the \(u^4\) term \(b^4-3b^2c+c^2\) vanishes. The identity \((2c-3b^2)^2=5b^4\) forces \(b=c=0\) integrally on each side, contradicting \(c_1(E_L)-c_1(E_R)=3u\). The three directions may differ, with \(a,y,\Delta\) common.

| Level \(t\) | Count lower bound | Count upper bound | \(1-5A-t\) |
| --- | --- | --- | --- |
| \(3339/10000\) | \(2288957/927500\) | \(3028957/927500\) | \(1/10000\) |
| \(53/250\) | \(296601/132500\) | \(463101/132500\) | \(61/500\) |
| \(5427/20000\) | \(3581701/1507500\) | \(5061701/1507500\) | \(1253/20000\) |

## Global window and latitude budget

At every center the conditional Haar mean of \(F\) is quadratic in the latitude \(t'=|\langle w,w_0\rangle|^2\). The moments \(1,1/5,1/15\) give the quadrature nodes \(1,1/6\) with weights \(1/25,24/25\), so \(F(w_0)\le B-\gamma y^2\). For \(0<v\le1/4\), the reciprocal lemma gives \(\sum1/\lambda\le2+3/v\Rightarrow F\ge6v^2\) on positive spectra. One can minimize \(F\) at fixed reciprocal sum, breaking ties by minimizing the sum of squared reciprocals. With two reciprocals above one and fixed sum, their contribution is a constant divided by their product. Averaging or moving one reciprocal to one therefore gives a minimizer with all nonunit reciprocals equal. Testing the six possible numbers of unit entries proves the bound. For \(v_0=9/40\), \(6v_0^2-B=4023/500000>0\). For \(L_y=B-\gamma y^2\), the variable choice \(v(y)=7/80+L_y/(21/10)\) lies between \(7/80\) and \(79909/350000<1/4\). The difference \(6v(y)^2-L_y\) is a square. At equality, apply the reciprocal test with \(v+\epsilon\) and pass to the limit. The cube inequality then gives \(F\ge6e_4/(3+2v)\), also for singular spectra since \(e_5=0\).

Remove one marked occurrence at each crossing and sort the four other squares. Set \(R=\sum r_i+f-2\), \(F_4=2+R^2-\sum r_i^2-f^2\) and \(h_t=1-A-t\). The four-cube tests give \(F_4\ge0\) and \(e_3\ge R\), so \(e_4\ge tR\). The trace bound gives \(R\ge h_t-y>0\). The constant fourth-minor term at latitude \(1/6\) has weight \(1/[9(3+2v_0)]\), and \(F(w_0)=F_4+2tR\). Consequently
\[
 F_4+\tfrac56\Delta+\gamma y^2+c_tR\le B,\qquad
 c_t=t\bigl(2+1/[9(3+2v_0)]\bigr).
\]
The convex polynomial \(\gamma y^2+c_t(h_t-y)-B\) must be nonpositive. At the lower-reference endpoint \(59/500\) it is left of the vertex \(234101/718750\) and has excess \(143203/431250000\). At the upper-reference endpoint \(111/250\) it is right of \(133772/646875\) and has excess \(721103/1552500000\). This proves the claimed common window.

At \(s=5427/20000\), \(h=h_s=11909/20000\) and \(z=R-h+y\ge0\). The preliminary budget gives \(R\le38805577/76098600<13/25\) and \(F_4+5\Delta/6\le D_*=106672842807/2645000000000\). If \(\delta=2-r_1-r_2\ge d=1/20\), the sorted vector \((1,1-d,R+d,0)\) majorizes the four remaining squares. Its defect is \(2d(1-d-R)>43/1000\), above \(D_*\). Thus \(0\le\delta<1/20\), \(0\le\Delta\le6D_*/5<49/1000\). For \(f\le1/10\) the lower bound on \(w=h-y-f\) is \(1029/20000\), \(f<s\), and \(s+r_3<1\). The marked occurrence and the two top squares plus \(r_3\) form an invertible retained block even for \(f=0\) or repeated squares. The bottom functional has coefficient norm squared \(q\), with \(0\le q\), \(f+q\le1\) by the entry cap. Through the new three-plane join \(f\le7/200\), the trace lower bound with spread charged is at least \(360401/295000>1\), with the zero-spread bound at most two.

At the final crossing the variable reciprocal term and phase orthogonality give the coefficients \(\rho/5,\rho,5\rho\) on \(e_4,J_1,J_2\), where \(\rho=5/[9(3+2v(y))]\) and \(J_j\) is the mean squared coefficient norm of degree \(j\) in the fourth minors. The coefficients follow by multiplying \(24\cdot6/(3+2v(y))\) by \((1/6)^{4-j}(5/6)^j\). This proves the necessary inequality
\[
\mathcal E=\gamma y^2-B+\tfrac56\Delta+F_4+2sR+\rho(y)(e_4/5+J_1+5J_2)\le0.
\]

## Independent slack calculation

Put \(W=R-f=w+z\), \(p=sr_1r_2r_3\), \(m_1=\min(s(1-\delta),W)\). The off-diagonal first minors have weights \(\ge sW\), with the two large weights per side \(\ge m_1\). The side trace and the two entry caps give their total at least \(sW+2m_1(H_5-1/2-q/4)\), where \(H_5=(3-a-\sqrt{y^2+4\Delta/5}-f)/4\). The five principal linear minors have a weighted combination with ratios \(\alpha_i/d_i=(1/4,1/4,1,1,-3/2)\) for the five diagonal singular values \(d_i\). It extracts \(5\sqrt p\,C_{55}/2+3\sqrt{pf}(C_{11}/d_1+C_{22}/d_2)/4\). Its squared coefficient denominator is \(\mathcal N=(r_1+r_2)/16+s+r_3+9f/4\). Cauchy–Schwarz and Young with share \(99/100\) produce \(qm_1(K-1)/2\) after the off-diagonal \(q\) charge, where \(K=25(99/100)p/(8m_1\mathcal N)\). The error costs at most \(99\cdot 9sf\delta/[32(1-d)]\). Continuity of the polynomial combination covers \(f=0\).

On each tile, \(p/m_1\ge\max(s,w_l)\) and \(\mathcal N\le t+z+15\delta/16\), where \(t=1/8+s+h-y_l+5f_u/4\). The separate coarse guard \(1/8+2s+d+9f_u/4<25(99/100)s/8\) ensures \(K-1>0\) where \(m_1\) is replaced by \(m-s\delta\), \(m=\min(s,w_l)\). The reciprocal tangent then gives the constant and two linear debits. The mixed term has nonnegative sign. For the other first-minor term, the replacement of \(m_1\) by \(\min(s,W)\) costs at most \(s\delta/2\) because \(H_5-1/2\in[0,1/4]\). The spread-root substitution costs at most \(s\Delta/(5y_l)\) before weighting by \(\rho\). Expansion gives \(F_4\ge2fW+2\delta(1-R+f-\delta)\) and \(e_4\ge sR+[1+(2-d)s]fW\), retaining the \(z\) credits.

The resulting baseline can be evaluated using exact Bernstein coefficients for the quartic numerator after clearing the positive \(\rho\) denominator. For fixed \(y\), the scalar floor is concave in \(f\), with branch quadratic coefficient at most \(-2+\rho(y)/2<0\) and downward slopes at the two kinks. Thus the scalar calculation takes the two closed \(f\) endpoints of each tile and splits at \(w=s\) before taking a lower Bernstein coefficient. The inherited first-minor and spectral slack expressions then give these minima over 36,720 closed tiles of the residual root, scaled by \(10^{12}\) and rounded down.

| Baseline | \(\delta\) credit | \(z\) credit | \(\Delta\) credit |
| ---: | ---: | ---: | ---: |
| \(-9458732817\) | \(1122841479221\) | \(521054086152\) | \(803945582528\) |

Dropping \(J_2\ge0\), the entire half-space \(\delta+z/2+4\Delta/5\ge19/2000\) has excess at least \(41267183/10^{12}\), including equality. Therefore the low-slack side gives \(\delta<19/2000\), \(z<19/1000\), and \(\Delta<19/1600\). The closed residual root \([61/200,89/250]\times[0,9/2500]\times[13/25,18/25]\) takes \(\Delta\le19/1600\) with all inherited admissible \(\delta,z\), so it includes the relative \(f=0\) boundary. The smallest exterior, high-slack and residual floors reported by R258 are \(359\), \(41194313\), and \(53104\), respectively, in units of \(10^{-12}\). On these analytic inputs the positive cover contradicts \(\mathcal E\le0\). Compactness of the original feasible Grams follows from the product-basis trace cap of 25, PSD and closedness. The continuous top-five sum is attained, giving a strict objective bound.


## Retained numerator and scalar slack

Set \(W=R-f\), \(p=sr_1r_2r_3\), \(m_1=\min(s(1-\delta),W)\) and \(\mathcal N=(r_1+r_2)/16+s+r_3+9f/4\). The principal-minor surplus uses \(K=25\theta p/(8m_1\mathcal N)\) and \(\theta=99/100\). The inequality \(p/m_1\ge s\) follows from \(p\ge sW\). The second bound \(p/m_1\ge r_3\) follows because \(r_1r_2\ge1-\delta\) and \(m_1\le s(1-\delta)\). On a closed tile let \(w_l=h-y_u-f_u\), \(m=\min(s,w_l)\), \(t=1/8+s+h-y_l+5f_u/4\) and \(N_*=25\theta s\max(1,w_l/s)/8\). Then \(p/m_1\ge\max(s,w_l)\) and
\[
 K \ge \frac{N_*}{t+z+15\delta/16}.
\]
The inherited positive surplus guard and \(m>sd\) with \(d=1/20\) allow replacing \(m_1\) by \(m-s\delta\). Applying the reciprocal tangent and discarding its nonnegative cross term gives
\[
 \frac{q m_1(K-1)}2
 \ge
 \frac{q_l m u}2
 -\frac{q_u}2\left(su+\frac{15mN_*}{16t^2}\right)\delta
 -\frac{q_u mN_*}{2t^2} z,\qquad u=N_*/t-1>0 .
\]
The original Young debit still uses \(\theta=99/100\). The \(e_4/5\) and spread credits apply with the new tangent coefficients. The numerator improves the zero-slack baseline where \(w_l>s\). The central evaluator uses 16 closed shifted-deficit intervals and its \(\Delta=1/50\) split. The #3441 evaluators use their original guards and debit formulas with the new trial constants.

A \(51\times36\times20\) grid of closed rational tiles over the omitted root bounds the baseline and the coefficients of \(\delta,z,\Delta\) after the first-minor, Young, \(e_4\) and spread terms. The spread credit comes from \(\sqrt{y^2+4\Delta/5}\le y+2\Delta/(5y_l)\) for \(\Delta\ge0\). The grid gives a baseline strictly greater than \(-19/2000\) and credits at least \(1,1/2,4/5\), respectively. The nonnegative quadratic cofactor term can be dropped for this calculation. Thus \(\mathcal E\), which must be nonpositive at the crossing, is positive on the discarded slack half-space, including its equality boundary.

## Closed-cover geometry

The central band \(y\in[1/4,2/5]\) through \(f=7/200\) is tiled with closed Cartesian roots, omitting one root. The neighboring roots cover its two \(y\) faces, two \(q\) faces and upper \(f\) face. Its \(f=0\) face stays in scope of the residual domain. Each bisection retains both closed children and the verifier checks the exact root measure. A tile can be discarded by the bottom-entry cap only if \(f_l+q_l>1\). The first guarded box replays to the same exact result row and removes the displayed closed intersection. The second guarded box lies below the remaining open \(q\) interval.

The exterior wings use the #3441 three-plane estimate through \(f=7/200\). Endpoint covers at \(f=7/200\) and \(1/10\) certify the scalar band by pointwise concavity. For \(f\ge b=1/10\), the cap proof works with the new \(b\). When \(f\le R/2\), \(2f(R-f)\ge2b(R-b)\) by monotonicity. Otherwise \(f\le r_3\) implies \(f-R/2\le\delta/2\), hence \(2f(R-f)\ge R^2/2-\delta^2/2\ge 2b(R-b)-d\delta/2\). The verifier checks the remaining \(\delta\) and \(\Delta\) credits on each tile at this \(b\). The joins therefore use \(7/200\) and \(1/10\) at this trial.


## Cofactor on the bottom direction

At the crossing write \(P(w_0)=D\oplus k\), with \(D=\operatorname{diag}(\sqrt{r_1},\sqrt{r_2},\sqrt s,\sqrt{r_3})\) and \(k=\sqrt f\). In \(w_0^\perp\simeq\mathbb C^4\), write \(P(v)=\begin{pmatrix}M(v)&U(v)\\V(v)&\ell(v)\end{pmatrix}\) where \(\ell(v)=\sqrt q\,e^*v\), \(\|e\|=1\). Put \(p=(\det D)^2\) and \(t(v)=\operatorname{tr}(D^{-1}M(v))\). Then \(J_2\) is the Haar mean square of the quadratic coefficient \(H_2(v)=[\zeta^2]\operatorname{adj}(P(w_0)+\zeta P(v))\). Write
\[
Q(v)=UV-\ell M+k(MD^{-1}M-tM).
\]
The usual cofactor extraction is pointwise. Indeed, put \(Y=D^{1/2}(H_2)_{1:4,1:4}D^{1/2}\). Expansion of the retained block inverse and determinant through degree two gives
\[
Y-(\operatorname{tr}Y+k(H_2)_{55})I/3
  =\sqrt p\,D^{-1/2}Q(v)D^{-1/2}.
\]
The extraction fixes the traceless part and its trace coordinate is the functional \((b,c)\mapsto-(b+2kc)/3\), with squared norm \((1+4f)/9\le1\). Multiplications by \(D^{1/2}\) contract the Frobenius norm. Consequently \(\|H_2(v)\|_F\ge\sqrt p\|Q(v)\|_F\), including \(f=0\).

Use \(b=q/(1-f)\), \(d_f=b-q\), and \(A'_i=I-G_i-b ee^*\), where \(G_U,G_V\) are the coefficient Grams of \(U,V\). The bottom row and column cap on \(x_0w_0+v\) gives \(A'_i\succeq0\) by the Schur complement of \(1-f\). Set \(a_i=e^*A'_ie\), \(S_f=a_U+a_V\) and \(L_0=1-q\). At \(v=e\), the row and column masses are \(1-b-a_i\). Compress \(P(e)\) using the unit directions of \(U(e)\) and \(V(e)^*\) together with the bottom vectors. Its \(2\times2\) entries are \(m,u,v,\sqrt q\), with off-diagonals \(u,v\ge0\). Writing \(g=uv\), the determinant of the contraction defect yields
\[
|L_0m+\sqrt q\,g|^2
 \le (L_0-u^2)(L_0-v^2)=(a_U+d_f)(a_V+d_f).
\]
The identity \(L_0(g-\sqrt q\,m)=g-\sqrt q(L_0m+\sqrt q\,g)\) retains the denominator \(L_0\). On a deficit interval \(L\le S_f\le U_*\), one has
\[
g^2\ge(1-b)(1-b-U_*)_+,\qquad
\sqrt{(a_U+d_f)(a_V+d_f)}\le U_*/2+d_f.
\]
The same singular vectors compress \(MD^{-1}M\) in absolute value to at most \(\|D^{-1}\|\sqrt{(1-u^2)(1-v^2)}\). This follows from the row and column norm defects of the full \(P(e)\). The complement factor is at most \(\min(1,b+U_*/2)\), and \(|m|\le1\). Thus
\[
\frac{\|H_2(e)\|_F}{\sqrt p}\ge
\left[
\frac{\big(\sqrt{(1-b)(1-b-U_*)_+}-\sqrt q(U_*/2+d_f)\big)_+}{1-q}
-k\left(\|D^{-1}\|\min(1,b+U_*/2)+|t(e)|\right)
\right]_+ .
\tag{1}
\]
If an off-diagonal vanishes, the positive part in the disk term is zero and the inequality holds as well.

Let \(K=e^\perp\) in the perpendicular input space. In a basis beginning with \(e\), the quadratic monomial along \(e\) is orthogonal to every monomial on \(K\), by coordinate phase invariance. Its squared Haar weight is \(1/10\) in dimension four. The kernel-restriction mean square has weight \(3/5\), from the ratio of the degree-two Haar coefficient normalizations \(2/(4\cdot5)\) and \(2/(3\cdot4)\). Thus
\[
J_2\ge \frac35\mathbb E_K\|H_2\|_F^2+\frac1{10}\|H_2(e)\|_F^2.
\tag{2}
\]
Both terms use the same deficit interval. This keeps the tradeoff between the small-deficit disk signal and the larger-deficit gain in the kernel signal. The \(f=0\) specialization keeps the orthogonal monomial contribution with no retained-block remainder. Equation (1) controls the positive-\(f\) terms.

## Kernel and slack bounds

On a closed tile with endpoints indicated by subscripts \(l,u\), use \(w=h-y-f\), \(w_l=h-y_u-f_u\), \(w_u=h-y_l-f_l\), \(h=11909/20000\), and \(A=333/2500\). Then \(r_3=w+\delta+z\), \(p\ge sw_l\) and \(\|D^{-1}\|\le1/\sqrt{\min(s,w_l)}\). Take \(x=2-A-y_u-f_u\), \(u_\Delta=2\Delta/(5y_l)\), \(X=x-u_\Delta\), and \(b_l=q_l/(1-f_l),\ b_u=q_u/(1-f_u)\). The side marginal trace bounds and \(e^*G_ie=1-b-a_i\) give kernel traces \(t_i\ge X+d_f+a_i\). For the common deficit interval put \(\lambda=\min(1,L+2f_lb_l)\). The kernel signal \(H_K=\mathbb E_K\|U\|^2\|V\|^2\) and complement \(C_K=\mathbb E_K(1-\|U\|^2)(1-\|V\|^2)\) satisfy
\[
\begin{aligned}
H_K&\ge H_b(X)=\big[X^2+(X-1)^2+(2X-1)\lambda\big]/12,\\
C_K&\le C_b(X)+H_K-H_b(X),\\
C_b(X)&=\big[(3-X)^2+(2-X)^2+(2X-5)\lambda\big]/12.
\end{aligned}
\]
For clarity, the product trace of two positive contractions on \(K\) with traces \(t_U,t_V\ge X\) is at least \((X-1)^2+(X-1)(t_U+t_V-2X)\). Minimize with each trace fixed by taking a contraction with at most one fractional eigenvalue in each factor and pairing their spectra in reverse order. The minimum is \((t_U-1)(t_V-1)\) for both traces in \([1,2]\), and at least its affine lower bound above if either exceeds 2, since the product-trace minimum has slope 1 there. Add the trace product and divide by \(3\cdot4\) for the Haar signal. The identity \(C_K=1-(t_U+t_V)/3+H_K\) gives the complement estimate. An independent upper bound on \(C_K\), used for variable trace losses, is \(\big[(3-X_{\min})^2+1+(2-X_{\min})^2\big]/12\), where \(X_{\min}=x-2(19/1600)/(5y_l)\). This follows from the complement traces at most \(3-X_{\min}\in[1,2]\) and Frobenius Cauchy–Schwarz, since the squared Frobenius norm at fixed trace is maximized with at most one fractional eigenvalue.

To bound \(t\), subtract \(\langle P(w_0),P(v)\rangle_F/s\). The coefficient of the mode marked \(s\) cancels. The two top entries give the bound \((1/s-1)\sqrt{2\delta}\) by their entry caps. The retained \(r_3\) entry gives \(L_t(|s-w|+\delta+z)\) with \(L_t=\sqrt{(1-w_l)/w_l}/s\). The centered coefficient marginal has squared Frobenius norm \(5y^2/4\) and its \(w_0\) entry is \(-y+z-(A-a)\), with \(0\le z-(A-a)\le z\). The complementary trace bounds its squared norm below by one quarter of that diagonal square, giving squared off-diagonal coefficient norm at most \(5yz/4\). Hence the common variable loss is
\[
T_{\rm loss}=(1/s-1)\sqrt{2\delta}+\sqrt{5y_u z/4}/s+L_t(\delta+z).
\]
The intercept on \(K\) is \(L_t\max(|s-w_l|,|s-w_u|)\). At \(e\) add at most \(k\sqrt q/s\) to the intercept for the bottom entry.

The kernel disk has \(\ell=0\), which gives the cofactor amplitude \([\sqrt{H_K}-k(\|D^{-1}\|+\sqrt{3/5}\|t|_K\|_{\rm coeff})\sqrt{C_K}]_+\) for \(\|H_2\|_{L^2(K)}/\sqrt p\). The factor \(\sqrt{3/5}\) follows by symmetrizing the product of a linear coefficient tensor for \(t\) and a quadratic coefficient tensor for the complement, then taking the ratio of the degree-three and degree-two Haar norms in dimension three. Let \(\Theta\) be the upper constant coefficient after using the kernel trace intercept. The verifier checks \(\Theta\le1\) and \(\Theta^2 H_b(x)\le C_b(x)\). Since \(H_b\) increases and \(C_b\) decreases on the range of \(X\), the same guard at \(X\) makes \(\sqrt H-\Theta\sqrt{C_b(X)+H-H_b(X)}\) nondecreasing for \(H\ge H_b(X)\). Subtract the remaining \(k\sqrt{3/5}T_{\rm loss}\) times the independent complement ceiling's square root. The signal root is convex in \(X\), as it is a positive multiple of the norm of \((2X-1+\lambda,\sqrt{1-\lambda^2})\). Its derivative at \(x\) gives a lower tangent. The complement root has absolute slope at most \(1/\sqrt6<5/12\).

## Latitude enclosure and exact replay

The retained-numerator estimate gives the scalar and first-order lower bound on \(\mathcal E-5\rho(y)J_2\). The verifier encloses it as a tile constant plus positive credits for \(\delta,z,\Delta\). Its tile constant minimizes \(\gamma y^2+2s(h-y)-B\) exactly on the closed \(y\) interval and bounds each positive remaining scalar term by endpoints. It uses R256's retained numerator \(25(99/100)\max(s,w_l)/8\) in the first-minor surplus, R256's fourth-minor \(z\) credit and spread tangent, and the inherited Young debit.

For each closed deficit slice, the proof uses (1) and the kernel bound in (2), multiplied by the lower weight \(5\rho(y_l)sw_l\). The verifier supports the two squared positive parts with their tangents at the outward lower intercepts. It then adds both losses before charging the scalar credits. For a credit \(c>0\) and a square-root debit \(d\sqrt v\), \(cv-d\sqrt v\ge-d^2/(4c)\) for all \(v\ge0\). The verifier checks positivity after every linear debit. The resulting minimum over the deficit slices bounds the tile for all admissible \(\delta,z\), and \(0\le\Delta\le19/1600\).

Each tile uses 32 closed slices of \([0,2(1-b_l)]\), which contains all possible \(S_f\). Each bisection keeps both closed children. Exact leaf volumes sum to \(459/12500000\). Directed square-root rounding uses integer square roots with denominator \(10^{12}\). The final floor rounds down on the same grid. The fixture includes the worst tile and a digest of the closed leaves with their directed floors and depths.


## Cover and reproduction

The exterior and low-slack residual share the closed root
\[
[61/200,89/250]\times[0,9/2500]\times[13/25,18/25]
\]
in \((y,f,q)\). The exterior check includes the closed scalar faces at \(f=7/200\) and \(1/10\). When the slack is at least \(19/2000\), a cofactor-free lower bound excludes every point in the residual root. Below that threshold \(\Delta<19/1600\), so the bottom-direction bound applies throughout the same root. These checks include the slack equality and all geometric seams. The resulting positive lower bound contradicts \(\mathcal E\le0\).

| Cover | Count | Lower bound multiplied by \(10^{12}\) and rounded down |
| --- | ---: | ---: |
| Exterior leaves and endpoints | 10,547 | 359 |
| Residual tiles with high slack | 36,720 | 41,194,313 |
| Residual leaves with low slack | 4,903 | 53,104 |

The exterior replay uses the corrected \((r+1)S\) coefficient for the third Haar moment of the shifted contraction. The separate rank-one branch uses the complement identity in the predecessor proof for its \(-qS\) term. The verifier checks the original local counterexample and the corrected inequality with rational arithmetic. [Predecessor complement calculation](residual-gram-crossing.md) · [Contraction correction](residual-gram-crossing-14335.md)

Run the assertion-enabled replay from this directory with Python 3.10 or later.

```bash
set -o pipefail
python3 -IBS verify_residual_gram_crossing_14334.py | cmp - residual-gram-crossing-14334.replay.json
```

The replay verifies the SHA-256 of each input and the Git blob identity of the three correction files. It uses the existing published 14.3357 and 14.335 inputs directly. The additional source files encode the two reference levels, the guards, the exterior partition, an independent point calculation, and the final bottom-direction bound. The manifest maps these sources to the temporary paths expected by the individually verified programs. The arithmetic witness does not depend on a machine-local directory. [Input manifest](14334-inputs/manifest.json) · [Verifier](verify_residual_gram_crossing_14334.py) · [Expected output](residual-gram-crossing-14334.replay.json)
