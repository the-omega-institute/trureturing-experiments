# Strict complex five-mode bound from individual entry caps

Let \(M\) be the maximum sum of the top five eigenvalues of a Hermitian positive semidefinite Gram on \(\mathbb C^5\otimes\mathbb C^5\) with unit product-vector cap. The certificate proves \(M<28719/2000\). Its minimum rational surplus is \(318408389051/790053750000000\). The replay derives both polynomials and checks their minima on closed intervals using exact fractions. The analytic reduction from the Gram problem is given below.

## Three parameter choices and the trace budget

Spectrally truncate an admissible Gram to its top five eigenvalues. The PSD order preserves the product cap and the truncated trace \(\tau\) equals the original objective. Factor the truncated Gram into five vectorized matrix modes \(A_i\), padding with zeros if needed. The cap is equivalent to
\[
\sum_i|x^*A_i z|^2\le\|x\|^2\|z\|^2.
\]
Duality gives \(\|P(w)\|_{\rm op}\le\|w\|\) for \(P(w)=\sum_i w_i A_i\). Since \(x^*=\bar x^\top\) and the three input vectors range freely, the resulting complex trilinear bound also holds with any index chosen as the pencil parameter. Each single-index Hermitian Gram marginal \(H_i\) has trace \(\tau\). Write
\[
a=3-\tau/5,\qquad m=3-a,\qquad h_i=\|H_i-mI\|_F^2.
\]
The covariance convention in each slot may conjugate a marginal, which preserves its trace, eigenvalues and Frobenius norm.

For the pencil in orientation \(i\) and a Haar unit parameter \(w\), let \(X=P(w)^*P(w)\), \(T=\operatorname{tr}X\), \(D=\operatorname{tr}(X-X^2)\), and \(F=2e_2(X)-4T+6\). Here \(e_j\) is the \(j\)-th elementary symmetric polynomial in the eigenvalues. Their range is \([0,1]\). The Haar identities \(\mathbb E\,w_p\bar w_q=\delta_{pq}/5\) and
\[
\mathbb E\, w_p\bar w_q w_r\bar w_u
  =(\delta_{pq}\delta_{ru}+\delta_{pu}\delta_{rq})/30
\]
follow from unitary invariance and normalization of the first and second tensor moments on the symmetric powers. The two fourth-moment pairings give \(\mathbb E T^2=(\tau^2+\operatorname{tr}H_i^2)/30\) and \(\mathbb E\operatorname{tr}X^2=(\operatorname{tr}H_j^2+\operatorname{tr}H_k^2)/30\), with \(j,k\) the two other indices. Using \(\operatorname{tr}H_i^2=5m^2+h_i\) yields
\[
\mathbb E T=m,\qquad
30\mathbb E D=30a-10a^2-h_j-h_k,\qquad
30\mathbb E F=20a^2+h_i-h_j-h_k.
\]
In particular \(D\ge0\) implies \(a\ge0\).

At a Boolean vertex with \(\ell\) ones, \(F=2\binom{\ell}{2}-4\ell+6\). The replay checks \(F\ge2e_4-4e_5\ge0\) on all six vertex types of the 5-cube. Multiaffinity extends the inequalities to the whole cube by convex interpolation. Adding the two nonnegative expectations of \(F\) for orientations \(j,k\) gives \(h_i\le20a^2\).

Choose \(i\) minimizing \(h_i\), and set \(y=\sqrt{4h_i/5}\) and \(\Delta=h_j+h_k-2h_i\ge0\). Pairing \(H_i-mI\) with \(ww^*-I/5\), whose Frobenius norm is \(\sqrt{4/5}\), gives \(|T-m|\le y\le4a\). Each side marginal has centered norm squared at most \(h_i+\Delta\), so its quadratic form on unit vectors is bounded below by \(3-a-\sqrt{y^2+4\Delta/5}\). The moment identity becomes
\[
25\mathbb E F=\tfrac{50}{3}a^2-\tfrac{25}{24}y^2-\tfrac56\Delta .
\]
Assuming \(\tau\ge28719/2000\) gives \(0\le a\le A=(15-28719/2000)/5=1281/10000\).

## The crossing and the latitude estimate

Use \(s=5/17\). If the eigenvalues avoid \(s\), their count \(N\) above \(s\) is constant by continuity and connectedness. For \(\lambda\le s\), \(1-\lambda\ge s\), while for \(\lambda>s\), \(\lambda\ge s\). These give
\[
|\lambda-\mathbf 1_{\lambda>s}|\le \lambda(1-\lambda)/s .
\]
Hence \(|N-(3-a)|\le\mathbb E D/s\le a/s\), and the rational bounds give \(2<N<4\).

The left and right rank-three spectral subspaces above \(s\) then form complex bundles \(E', E\) over \(\mathbb{CP}^4\). The phase-invariant spectral projections are continuous by the gap, and the pencil gives the fibrewise isomorphism \(L\otimes E\cong E'\) via \(w\otimes v\mapsto P(w)v\), with \(L\) the tautological line. For either rank-three bundle its rank-two orthogonal complement has total Chern class \(1+bu+cu^2\), with integral \(b,c\) and \(u=c_1(L)\). The ambient rank-five bundle is trivial, so the rank-three class is the inverse. Its coefficient of \(u^4\) must vanish in \(\mathbb Z[u]/(u^5)\):
\[
b^4-3b^2c+c^2=0,\qquad (2c-3b^2)^2=5b^4.
\]
Irrationality of \(\sqrt5\) forces \(b=c=0\). Both rank-three first Chern classes therefore vanish, contradicting \(c_1(E')=c_1(E)+3u\). Thus there is a unit direction \(w_0\) with an eigenvalue equal to \(s\).

Remove one occurrence of \(s\) at \(w_0\), sort the four remaining eigenvalues \(r_1\ge r_2\ge r_3\ge r_4\), and set
\[
R=\sum r_\ell-2,\qquad F_4=2e_2(r)-4\sum r_\ell+6.
\]
The 4-cube vertex tests give \(F_4\ge0\) and \(e_3(r)\ge R\). Appending \(s\) gives \(F(w_0)=F_4+2sR\), \(e_4(X(w_0))=e_4(r)+s e_3(r)\ge sR\), and the trace bound gives \(R\ge1-a-s-y\).

For positive eigenvalues, Cauchy–Schwarz gives \(e_5/e_4=(\sum_\ell1/\lambda_\ell)^{-1}\le T/25\). If any eigenvalue is zero, \(e_5=0\) and \(e_5\le Te_4/25\) still holds. From \(T\le3+3A<17/5\),
\[
F\ge(2-4(17/5)/25)e_4=\kappa e_4,\qquad \kappa=182/125.
\]

Choose singular-vector bases at the crossing so \(B=P(w_0)=\operatorname{diag}(\sqrt{\lambda_1},\ldots,\sqrt{\lambda_5})\) with decreasing \(\lambda_\ell\). For Haar unit \(v\perp w_0\) put \(C=P(v)\) in these bases. At a latitude \(t=|\langle w_0,w\rangle|^2\), phase invariance allows the representation \(w=\sqrt t\,w_0+\sqrt{1-t}\,v\). Its conditional mean \(q_F(t)\) has degree at most two because \(F\) extends homogeneously to bidegree \((2,2)\) by inserting \(\|w\|^2\) into its lower-degree terms. Averaging the phase of \(v\) removes terms with different degrees in \(v\) and \(\bar v\). The Haar density \(4(1-t)^3\) follows by normalizing five independent complex Gaussians, whose squared moduli are independent exponentials. Integrating gives moments \(1,1/5,1/15\). Solving for one node at \(1\) gives the other node \(1/6\) and normalized weights \(1/25,24/25\). Therefore
\[
25\mathbb E F=F(w_0)+24 q_F(1/6).
\]

Cauchy–Binet expresses \(e_4(X)\) as a sum of squared moduli of all ordered \(4\times4\) minors. In the latitude expansion the global phase of \(v\) removes cross terms between degrees in \(C\). The squared contributions from degrees zero and one are \(t^4e_4(B^*B)\) and \(t^3(1-t)G_4\), where \(G_4\) is the sum of the mean squares of the linear coefficients in the minors of \(B+zC\). Combining the bounds gives
\[
25\mathbb E F\ge F_4+cs R+\rho G_4,\qquad
c=2+24\kappa(1/6)^4=\tfrac{6841}{3375},\qquad
\rho=24\kappa(1/6)^3(5/6)=\tfrac{91}{675}.
\]
Use \(R\ge1-a-s-y\) and complete the square with \(\gamma=25/24\), \(y_0=cs/(2\gamma)=27364/95625\):
\[
F_4+\rho G_4+\gamma(y-y_0)^2+\tfrac56\Delta
 \le L(a),\qquad L(a)=\tfrac{50}{3}a^2-cs(1-a-s)+\gamma y_0^2 .
\]
The positive quadratic and linear terms make \(L\) increasing on \(a\ge0\). Thus \(L(a)\le L(A)=2013936889/140454000000\) on the entire admitted \(a\)-interval.

## Rational bounds on the crossing spectrum

Every term on the budget’s left side is nonnegative. Since \(1/6<y_0<101/250\) and the square at each endpoint exceeds \(L(A)\), it follows that \(1/6<y<101/250\). The lower bound on \(R\) then exceeds \(173/1000\). Also \(csR\le25\mathbb E F\le (50/3)A^2\), giving \(R<23/50\).

The identity
\[
F_4=(2+R)^2-\sum_{\ell=1}^4 r_\ell^2-4(2+R)+6
\]
permits estimating \(F_4\) with a sorted comparison vector at the same trace and with larger prefix sums. Such a comparison vector has at least as large a sum of squares. In fact, the difference of squares is the sum of differences of entries weighted by the sum of the two sorted vectors, and summation by parts gives a nonnegative result.

Put \(b=7/100\). If \(r_4\ge b\), the comparison vector \((1,1,R-b,b)\) has larger prefix sums, since the first two entries are one and its first three sum to \(2+R-b\). It is sorted in the cube because \(R>2b\) and \(R<1\). Substitution gives \(F_4\ge2b(R-b)>L(A)\). Thus \(r_4<b<s\) and \(\lambda_5=r_4\). The comparison with \(b\) replaced by \(r_4\) yields
\[
F_4\ge2r_4(R-r_4)\ge(103/500)r_4.
\]
If \(r_2\le t_2=49/50\), the vector \((1,t_2,1+R-t_2,0)\) is sorted because \(R<2t_2-1\). Its first three prefix sums dominate those of \(r\) by \(r_1\le1\), \(r_2\le t_2\), and \(r_4\ge0\). It gives \(F_4\ge2(1-t_2)(t_2-R)>L(A)\), so \(r_1,r_2>49/50\).

## The eight off-diagonal minors and the principal minor

Since each entry of \(P(w)\) is a linear functional of norm at most one, the covariance of Haar \(v\) on \(w_0^\perp\) gives
\[
4\mathbb E|C_{\ell j}|^2\le1-|B_{\ell j}|^2.
\]
Specifically, the covariance is \((I-w_0w_0^*)/4\), so the left side is the squared norm of the entry functional minus \(|B_{\ell j}|^2\). The same covariance gives \(4\mathbb E CC^*=H_j-BB^*\) and \(4\mathbb E C^*C=H_k-B^*B\) in the corresponding bases, with a possible choice of marginal conjugation. The mean squared masses of row 5 and column 5 are therefore both at least
\[
H=(3-a-\sqrt{y^2+4\Delta/5}-r_4)/4.
\]

Write \(x^2=\mathbb E|C_{55}|^2\), \(p=\lambda_1\lambda_2\lambda_3\), and \(w_j=\prod_{i\le4,\,i\ne j}\lambda_i\) for \(j=1,\ldots,4\). For \(J=\{1,2,3,4\}\setminus\{j\}\), the minor with rows \(J\cup\{5\}\) and columns \(J\cup\{j\}\) has linear term \(\pm C_{5j}\prod_{i\in J}\sqrt{\lambda_i}\), since the three constant factors must be the shared diagonal entries. Swapping row and column sets yields the \(C_{j5}\) term. These are eight distinct minor positions.

Let \(k=14/75\) and \(d=\min(sR,k/2)-s r_4\). The 3-cube vertex check gives \(r_1r_2r_3\ge r_1+r_2+r_3-2=R-r_4>103/1000\). Since the top-four product is \(s r_1r_2r_3\), and dropping any factor in \([0,1]\) increases the product, all four weights exceed or equal \(d\). Each of the two largest weights is at least \(r_1r_2\min(s,r_3)\). Here \(r_3\ge R-r_4>103/1000\), and the rational comparisons give \(r_1r_2\min(s,r_3)>k/2\). Also \(0<d\le k/2\). In each off-diagonal group, let \(U\) be the mass on the two largest weights and \(V\) the mass on the other two. Then \(U+V\ge H-x^2\) and \(V\le1/2\) by the individual entry cap. Each group contributes at least \((k/2)(U+V)-(k/2-d)V\). The two groups together contribute at least \(k(H-x^2)-(k/2-d)\).

The principal minor on \(\{1,2,3,5\}\) is a ninth position. Its linear coefficient is \(\sqrt p\,C_{55}+Z\), where
\[
Z=\sqrt{\lambda_5}\sum_{i=1}^3 C_{ii}\prod_{j\le3,\,j\ne i}\sqrt{\lambda_j}.
\]
Cauchy–Schwarz and the diagonal entry caps give \(\|Z\|_{L^2}^2\le\varepsilon^2=(3/4)r_4(3-\lambda_1-\lambda_2-\lambda_3)\). The reverse triangle inequality gives a ninth contribution of at least \((\sqrt p\,x-\varepsilon)_+^2\). For \(z\ge\varepsilon\), subtracting \((2/3)z^2-2\varepsilon^2\) from \((z-\varepsilon)^2\) leaves \((z-3\varepsilon)^2/3\). For \(0\le z\le\varepsilon\), the proposed lower bound is nonpositive. Thus the ninth contribution is at least \((2/3)px^2-2\varepsilon^2\). We have \(p\ge r_1r_2s>7/25\) and \((2/3)(7/25)=k\), so adding the two groups yields
\[
G_4\ge d+k(H-1/2)-2\varepsilon^2.
\]

The top-three sum is at least \(r_1+r_2+s\), hence \(\varepsilon^2\le(14/25)r_4\). For \(y>1/6\) and \(\Delta\ge0\), the tangent bound \(\sqrt{y^2+4\Delta/5}\le y+(2/(5y))\Delta\le y+(12/5)\Delta\) follows by squaring the first upper bound. Substitution gives
\[
G_4\ge
 \min(sR,k/2)+\tfrac k4(1-A-y)
 -\tfrac{3k}{5}\Delta-(s+\tfrac k4+\tfrac{28}{25})r_4 .
\]
The available nonnegative budget terms cover the last two charges. The exact surpluses are \(5/6-\rho(3k/5)=138077/168750\) and \(103/500-\rho(s+k/4+28/25)=6241/688500\).

## Exact minimization of the two polynomials

The crossing constraint and the preceding bounds imply
\[
 L(A)\ge\gamma(y-y_0)^2+\rho\left[
       \tfrac k4(1-A-y)+\min\{s(1-A-s-y),k/2\}\right].
\]
Replacing \(a\) by \(A\) in the lower bounds for \(R\) and \(H\) only weakens them. Together with the monotonicity of \(L\), this makes the displayed necessary inequality uniform on \(0\le a\le A\).

For either choice \(u+vy\) inside the minimum, the coefficients of the right-side polynomial in ascending powers are
\[
 \left(\gamma y_0^2+\rho\big[\tfrac k4(1-A)+u\big],\
       -2\gamma y_0+\rho(v-\tfrac k4),\ \gamma\right).
\]
The two affine choices cross at \(y_*=(s(1-A-s)-k/2)/s=132829/510000\). For \(y\le y_*\) the constant \(k/2\) is the smaller term. For \(y\ge y_*\) the descending term is the smaller one. Both are equal at \(y_*\).

| Smaller affine term | Closed interval | Constant | Linear | Quadratic |
| --- | --- | ---: | ---: | ---: |
| \(s(1-A-s-y)\) | \([132829/510000,101/250]\) | \(99805329451/877837500000\) | \(-1105229/1721250\) | \(25/24\) |
| \(k/2\) | \([1/6,132829/510000]\) | \(90739750201/877837500000\) | \(-1036979/1721250\) | \(25/24\) |

For \(\alpha+\beta y+\gamma y^2\), its completed square has vertex \(-\beta/(2\gamma)\). Since \(\gamma>0\), the exact minimum on a closed interval is at the vertex clamped to that interval. The crossing branch’s vertex \(2210458/7171875\) is inside its interval, and the entry-cap branch’s vertex \(2073958/7171875\) is above its interval. Their interval minima are respectively
\[
 \tfrac{2911700847419}{197513437500000},\qquad
 \tfrac{192344938453}{11236320000000}.
\]
Subtracting \(L(A)\) from the smaller interval minimum leaves \(318408389051/790053750000000>0\), contradicting the necessary inequality for every \(y\) in the closed interval. This argument includes both outer endpoints and the switch.

The cap bounds each coordinate diagonal of the original Gram by one. PSD bounds its operator norm by its trace, so the closed feasible Gram set is compact. Its continuous top-five sum attains a maximum, giving the strict \(M<28719/2000\). For the companion lower bound, use the four modes \(E_{1j}-E_{j1}\), \(j=2,\ldots,5\), and \(E_{23}-E_{32}+E_{45}-E_{54}\). At bilinear inputs \((a,p),(b,q)\) their squared readings sum to \(\|a q-b p\|^2+|p^\top J q|^2\), where \(J\) is the real skew orthogonal matrix from the fifth mode on the last four coordinates. The product-norm deficit is the squared Hermitian inner product of the full inputs plus \(\|p\|^2\|q\|^2-|p^*q|^2-|p^\top Jq|^2\). Bessel’s inequality for the orthogonal equal-norm vectors \(p,J^*\bar p\) makes the latter nonnegative, including the zero case. The modes have disjoint entry supports and squared Frobenius norms \(2,2,2,2,4\), attaining \(12\).

## Exact replay

Run `python3 -IBS entry_cap.py` from this directory. The standard-library replay checks the cube vertices, Haar quadrature, comparison bounds, and exact minima of both branches. It prints the positive surplus for the full admitted interval. The [earlier interval and witness](README.md) give the complex Gram setup and a separate replay that checks the Chern polynomial and the attaining lower witness.
