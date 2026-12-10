# A strict upper bound for the full five-by-five PPT model

For real symmetric PSD Grams \(C\) on \(\mathbb R^5\otimes\mathbb R^5\) with flat real product readout and positive partial transpose, the attained maximum raw purity lies in
\[
\left[45,\frac{12201613}{250000}\right).
\]
The bound applies to the full exact-flat PPT class. Divide raw purity by 625 for the trace-one model. Every real centered contraction \(X=C-I\) in this class has \(\operatorname{rank}(I-X^2)\ge3\), which excludes the centered spectrum \((+1)^{12},0,(-1)^{12}\).

## Model and Schmidt equations

Write \(E=F=\mathbb R^5\). For \(C=C^{\mathsf T}\succeq0\), flat readout means
\[
(x\otimes y)^{\mathsf T}C(x\otimes y)=\|x\|^2\|y\|^2
\quad(x\in E,\ y\in F).
\]
With \(X=C-I\), polarization in both factors eliminates the symmetric-symmetric part of \(X\). Total symmetry leaves \(X\in\Lambda^2 E\otimes\Lambda^2 F\), identifying each alternating two-tensor with a skew matrix. Thus \(C^\Gamma=I-X\) for complex second partial transpose, and PPT is equivalent to \(\|X\|_{\rm op}\le1\). Also \(\operatorname{tr} X=0\), \(\operatorname{tr} C=25\) and \(\operatorname{tr} C^2=25+\operatorname{tr} X^2\). If \(m\) is the common positive and negative spectral mass of \(X\), at least one sign has at most 12 entries, so \(\operatorname{tr} X^2\le2m\le24\). Equality forces each eigenvalue into \(\{-1,0,1\}\), with 12 of each nonzero sign. [Baseline PPT bound](https://github.com/the-omega-institute/trureturing/pull/42512)

At that proposed endpoint, \(X^2=I-vv^{\mathsf T}\) and \(Xv=0\) for a real unit vector \(v\). Use independent local orthonormal bases \((e_i),(f_i)\) with \(v=\sum_i s_i e_i\otimes f_i\), \(s_i\ge0\), \(\sum_i s_i^2=1\). With \(B_{ik}\) the first-factor blocks, \(B_{ik}\) is skew and \(B_{ki}=-B_{ik}\). The exact equations are
\[
-\sum_k B_{ik}B_{jk}=\delta_{ij}I_F-s_is_j f_i f_j^{\mathsf T},
\qquad
\sum_k s_k B_{ik}f_k=0.
\]
The diagonal block equations are \(\sum_k B_{ik}B_{ik}^{\mathsf T}=I_F-s_i^2 f_i f_i^{\mathsf T}\). The argument below uses the basis-independent defect identity instead of solving separately for the Schmidt values.

## A projective bundle forces a large rectangle coefficient

For lines \([x]\in\mathbb{RP}(E)\) and \([y]\in\mathbb{RP}(F)\), let
\[
S_{[x],[y]}=(x\otimes F)+(E\otimes y).
\]
This defines a real rank-nine subbundle \(S\) of the trivial 25-plane bundle on \(\mathbb{RP}^4\times\mathbb{RP}^4\). If \(L,M\) denote the two tautological lines pulled back to the product, addition gives a surjection \(5L\oplus5M\to S\) with kernel \(L\otimes M\), so \(S\oplus(L\otimes M)\cong5L\oplus5M\).

Write \(p=w_1(L)\) and \(q=w_1(M)\). In \(H^*(\mathbb{RP}^4\times\mathbb{RP}^4;\mathbb F_2)=\mathbb F_2[p,q]/(p^5,q^5)\), the Whitney sum formula and \(w_1(L\otimes M)=p+q\) give
\[
w(S)^{-1}=\frac{1+p+q}{(1+p)^5(1+q)^5}
=(1+p+q)(1+p+p^2+p^3)(1+q+q^2+q^3).
\]
Its degree-seven component is \(p^4q^3+p^3q^4\ne0\). Every linear map \(G:E\otimes F\to\mathbb R^r\) with \(r\le15\) therefore has a nonzero kernel vector in at least one \(S_{[x],[y]}\). Otherwise the restrictions of \(G\) give a bundle injection \(S\hookrightarrow\underline{\mathbb R}^r\). Its orthogonal complement would have rank \(r-9\le6\) and total Stiefel–Whitney class \(w(S)^{-1}\), contradicting the degree-seven calculation. [Stiefel–Whitney axioms, Hatcher §3.1](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf#page=77)

Suppose \(X\) has a subspace of dimension at least ten on which the Rayleigh quotient is at most \(-a<0\). Take \(G\) to be orthogonal projection onto the orthogonal complement of that subspace. The projective bundle argument provides unit \(x,y\) for which the compression of \(X\) to \(S_{[x],[y]}\) has a Rayleigh quotient at most \(-a\). Let \(u=x\otimes y\). In the orthogonal decomposition
\[
S_{[x],[y]}=\mathbb R u\oplus(x\otimes y^\perp)\oplus(x^\perp\otimes y),
\]
the only possibly nonzero blocks of this compression couple the last two summands. Specifically, write \(X u\in x^\perp\otimes y^\perp\) as a matrix \(M_u\) from \(y^\perp\) to \(x^\perp\). Second-factor alternation gives
\[
\langle x\otimes b,X(c\otimes y)\rangle=-\langle c\otimes b,Xu\rangle
\quad(c\in x^\perp,\ b\in y^\perp).
\]
The compression has norm \(\|M_u\|_{\rm op}\). Hence unit singular vectors \(x'\perp x\) and \(y'\perp y\) can be chosen with
\[
r=\langle x'\otimes y',X(x\otimes y)\rangle=\|M_u\|_{\rm op}\ge a .
\]
Set \(A=\operatorname{span}(x,x')\) and \(U=\operatorname{span}(y,y')\). On \(R=A\otimes U\), the compression of \(X\) equals \(rJ_A\otimes J_U\), where \(J_A,J_U\) are the skew quarter turns in the displayed bases. Since its four basis columns already have norm \(r\) in \(R\), the contraction implies
\[
\|P_{R^\perp}X P_R\|_{\rm op}^2\le1-r^2,\qquad
\|P_{R^\perp}X P_R\|_F^2\le4(1-r^2).
\tag{1}
\]
The operator estimate follows by applying the contraction to an arbitrary vector in \(R\), whose projected image in \(R\) has squared norm \(r^2\) times its squared norm. Summing over four orthonormal columns gives the Frobenius estimate. In particular, for \(a=1\), \(R\) reduces \(X\) and the compression squares to \(I_R\).

## Exact rank obstruction

Suppose \(\operatorname{rank}(I-X^2)\le2\). At least 23 eigenvalues equal \(+1\) or \(-1\), so after changing the sign of \(X\) if needed there is a negative unit eigenspace of dimension at least 12. The projective bundle argument with \(a=1\) gives a reducing unit rectangle \(R=A\otimes U\). Put \(B=A^\perp\), \(V=U^\perp\), and decompose
\[
R^\perp=H\oplus N,\qquad
H=(A\otimes V)\oplus(B\otimes U),\qquad N=B\otimes V .
\]
Here \(\dim H=12\) and \(\dim N=9\). Write \(D=P_HX|_H\), \(T=P_NX|_H\). The block coupling \(A\otimes V\) to \(B\otimes U\) vanishes because swapping the second-factor indices identifies its entries, up to sign, with the block coupling \(A\otimes U\) to \(B\otimes V\). Thus
\[
D=(J_A\otimes K)\oplus(J\otimes J_U)
\]
for skew operators \(K\) on \(V\) and \(J\) on \(B\), each of dimension three. Since \(R\) reduces \(X\),
\[
I_H-D^2=T^{\mathsf T}T+P_H(I-X^2)|_H.
\]
The rank on the right is at most \(9+2=11\). If both skew operators had norm strictly less than one, \(I_H-D^2\) would be invertible. Consequently at least one skew operator has norm one. Exchanging the factors if necessary, take it to be \(K\). The real skew normal form gives a two-plane \(U'\subset V\) on which \(K\) acts as a unit quarter turn. The compression to \(A\otimes U'\) is a second unit rectangle, and (1) shows that it reduces \(X\).

Let \(W=U\oplus U'\), and let \(L_0=W^\perp\) be the remaining line of \(F\). Then \(X\) kills \(A\otimes L_0\). Reduction of \(A\otimes W\) gives zero coupling from \(A\otimes L_0\) to \(A\otimes W\). The coupling to \(B\otimes W\) is zero because swapping the second indices gives the coupling from \(A\otimes W\) to \(B\otimes L_0\). All entries into \(E\otimes L_0\) vanish by second-factor alternation. The kernel of \(X\) now has dimension at least two. Under the assumed defect rank bound, it must have dimension exactly two and the other 23 eigenvalues must be signs, contradicting \(\operatorname{tr}X=0\). This also gives the rank-one contradiction directly, since a two-dimensional kernel is already too large in that case.

## Explicit purity gap

Suppose \(e=\operatorname{tr}X^2\ge24-\epsilon\), where \(0<\epsilon\le 1/8\). Let \(m\) be the spectral mass on each sign. After replacing \(X\) by \(-X\) if needed the negative side has at most 12 eigenvalues, so \(12-\epsilon/2\le e/2\le m\le12\). That side has exactly 12 magnitudes, all at least \(1-\epsilon/2\). Also \(\sum_\lambda|\lambda|(1-|\lambda|)=2m-e\le\epsilon\). The sum of the positive magnitudes below \(1/2\) is at most \(2\epsilon\), and the sum of deficits from one among the positive magnitudes at least \(1/2\) is at most \(2\epsilon\). Thus the number \(h\) of positive magnitudes at least \(1/2\) satisfies \(h-2\epsilon\le m\le h+2\epsilon\), which forces \(h=12\). Write \(t\in[0,2\epsilon]\) for the remaining eigenvalue, including zero. Let \(Z\) be the 24-dimensional space of the large magnitudes and let
\[
D=\sum_{\lambda\text{ on }Z}(1-\lambda^2)=24-e+t^2\le\epsilon+t^2 .
\]

Denote by \(r\) the largest absolute rectangle coefficient \(\left|\langle e_2\otimes f_2,X(e_1\otimes f_1)\rangle\right|\) over local orthonormal pairs. Compactness gives a maximizing rectangle. For a unit tensor \(v\) of rank at most two, its real Schmidt decomposition \(v=s_1e_1\otimes f_1+s_2e_2\otimes f_2\) and double alternation give \(|\langle Xv,v\rangle|\le 2s_1s_2r\le r\), including rank one by taking \(s_2=0\). By the bundle conclusion applied to high spectral subspaces, neither sign can have ten magnitudes strictly larger than \(r\). Applying it to the negative space also gives \(r\ge1-\epsilon/2>1/2\).

Set \(\delta=1-r^2\) and \(\rho=1-r\). Each sign has at least three magnitudes \(a\) on \(Z\) with \(a\le r\), hence each has at least three squared deficits \(\ge\delta\). The total linear deficits \(\sum(1-a)\) on the negative and positive sides of \(Z\) are respectively \(12-m\) and \(12-m+t\). Select three magnitudes \(a\le r\) on each sign and reserve \(\delta\) from each squared deficit. On the positive selected values the excess \((r-a)(r+a)\) is at least \(r-a\) since \(a\ge1/2\) and \(r>1/2\). On the other positive values, \(1-a^2\ge1-a\). Thus the positive excess is at least \(12-m+t-3\rho\ge t\), using the three selected negative values to get \(12-m\ge3\rho\). It follows that \(D\ge6\delta+t\). Since \(t\le1/4\), we obtain
\[
\epsilon\ge6\delta+t(1-t),\qquad
0\le\delta\le\epsilon/6,\qquad
D-4\delta\le s:=4\epsilon/3-6\delta .
\tag{1}
\]
The last inequality uses \(t^2\le t(1-t)/3\le(\epsilon-6\delta)/3\).

Two spectral consequences of (1) will be used. Remove the two largest squared deficits on \(Z\) when estimating the deficit sum, so at least four of the remaining deficits are \(\ge\delta\). Then the second-largest squared deficit is at most \((D-4\delta)/2\le s/2\). Removing one eigenvector with the largest deficit from \(Z\) therefore gives a 23-dimensional invariant subspace \(Z_{23}\) on which
\[
\|Xz\|^2\ge (1-s/2)\|z\|^2.
\tag{2}
\]
Let \(p,q\) be the largest squared deficits on each sign of \(Z\). Then \(p,q\ge\delta\) and \(p+q\le D-4\delta\le s\), using the two other reserved deficits on each sign. Write \(a=\sqrt{1-p}\), \(b=\sqrt{1-q}\). The polynomial \((\lambda-a)(\lambda+b)\) is nonnegative on the spectrum on \(Z\), with \(a\) assigned to the positive sign. If \(z\) is a unit product vector in \(Z\), then \(\langle Xz,z\rangle=0\) and consequently
\[
\|Xz\|^2\ge ab\ge\sqrt{(1-\delta)(1-s+\delta)} .
\tag{3}
\]
For the last inequality, expand \((1-p)(1-q)\) and use \((p-\delta)(q-\delta)\ge0\).

### The maximizing rectangle and its complement

Let \(A\subset E,\ U\subset F\) be the maximizing planes, \(B=A^\perp,\ V=U^\perp\), and use
\[
R=A\otimes U,\quad H=(A\otimes V)\oplus(B\otimes U),\quad N=B\otimes V.
\]
The compression to \(R\) is a signed \(rJ_A\otimes J_U\), with \(J_A,J_U\) skew quarter turns in the respective orthonormal bases. Moreover \(P_HX|_R=0\). To see this, fix \(U\). The coefficient becomes the bilinear form of a skew operator on \(E\) with the two \(U\)-basis vectors fixed. Its norm is \(r\), since its maximizing unit pair can be taken orthogonal, and the chosen \(A\) attains the norm. Equality in Cauchy–Schwarz shows that the operator sends each \(A\)-basis vector to a signed \(r\) multiple of the other. The entries from \(R\) to \(B\otimes U\) therefore vanish. Fixing \(A\) yields the corresponding zero into \(A\otimes V\).

The two diagonal blocks of \(P_HX|_H\) are \(J_A\otimes K\) and \(J\otimes J_U\), where \(K\) and \(J\) are skew on \(V\) and \(B\) respectively. Write \(k=\max(\|K\|_{\rm op},\|J\|_{\rm op})\le r\), the last inequality following by varying a rectangle with its other factor fixed. The off-diagonal block has the same Frobenius norm as \(L=P_NX|_R\), since swapping the second indices exchanges the blocks coefficient by coefficient up to sign. By contraction and the compression on \(R\), \(L^*L\preceq\delta I_R\), so the off-diagonal block has operator norm at most \(2\sqrt{\delta}\). The symmetric operator with only the off-diagonal blocks has that same operator norm bound.

Let \(T=P_NX|_H\). Because \(\dim H=12,\ \dim N=9\) and \(\operatorname{codim}Z_{23}=2\), there is a unit vector \(z\in H\cap\ker T\cap Z_{23}\). Its image under \(X\) lies in \(H\). By (2),
\[
\sqrt{1-s/2}\le k+2\sqrt{\delta}.
\tag{4}
\]

### Two rectangles and a product vector

Swap the factors if necessary so that \(\|K\|_{\rm op}=k\). The three-dimensional skew operator \(K\) has a two-plane \(U'\subset V\) on which it is a signed \(kJ_{U'}\) and a perpendicular kernel line \(\mathbb R\ell\) with \(\ell\) unit. Put \(R'=A\otimes U'\) and \(W=U\oplus U'\). The compression to \(A\otimes W=R\oplus R'\) is block diagonal, with each block squaring to \(r^2 I_R\) or \(k^2 I_{R'}\). The block diagonal form uses \(P_HX|_R=0\). For every \(u\in R,v\in R'\), contraction gives
\[
\left\|P_{B\otimes\mathbb R\ell}X(u+v)\right\|^2
\le \delta\|u\|^2+\delta'\|v\|^2,\qquad \delta'=1-k^2\ge\delta .
\tag{5}
\]

The two-dimensional \(A\otimes\mathbb R\ell\) meets \(Z\) in a unit product vector \(a_0\otimes\ell\), with \(a_0\) unit. Its image is in \(B\otimes W\). The compression into \(A\otimes F\) vanishes by the reducing \(U\) block of the skew form on \(F\) with \(A\) fixed and by \(K\ell=0\). The components in \(E\otimes\mathbb R\ell\) vanish by second-factor alternation. Identify \(B\otimes\mathbb R\ell\) with \(B\) and define \(G_1:U\to B,\ G_2:U'\to B\) by applying \(P_{B\otimes\mathbb R\ell}X\) to \(a_0\) tensored with their inputs. Moving \(\ell\) to the other second-factor index gives
\[
\|X(a_0\otimes\ell)\|^2=\|G_1\|_F^2+\|G_2\|_F^2 .
\]
If \(\delta>0\), (5) gives \(S_1+S_2\preceq I_B\), where \(S_1=G_1G_1^*/\delta,\ S_2=G_2G_2^*/\delta'\). Hence \(\operatorname{tr}(S_1+S_2)\le3\) and \(\operatorname{tr}S_2\le2\) by its rank. Therefore
\[
\|X(a_0\otimes\ell)\|^2
=\delta\operatorname{tr}(S_1+S_2)+(\delta'-\delta)\operatorname{tr}S_2
\le\delta+2(1-k^2).
\tag{6}
\]
For \(\delta=0\), (5) gives \(G_1=0\) and \(\|G_2\|_F^2\le2\delta'\) directly.

### The strict cutoff

Set \(x=\sqrt{\delta}\), \(c=\sqrt{1-2\epsilon/3+3x^2}\), and \(g=\sqrt{(1-x^2)(1-4\epsilon/3+7x^2)}\). In the range \(0\le x\le\sqrt{\epsilon/6}\), \(c-2x>0\). Combining (3), (4), and (6) gives the necessary inequality
\[
f(x):=g+2(c-2x)^2-2-x^2\le0.
\tag{7}
\]
For \(\epsilon\le1/8\), the range has \(x\le3/20\), \(c,g\ge9/10\), \(c-2x\ge3/5\), and \(3x/c\le1/2\). Differentiation gives
\[
g'=\frac{x(6+4\epsilon/3-14x^2)}{g}\le\frac{37}{36},\qquad
f'=g'+4(c-2x)(3x/c-2)-2x<0.
\]
At the right endpoint, put \(d=\epsilon/6\). Here \(s=2d\) and
\[
f(\sqrt d)=1+4d-8\sqrt{d(1-d)} .
\]
The difference of the squares of the positive terms is \(1-56d+80d^2\), whose smaller root is \(d_*=(7-2\sqrt{11})/20\). Define \(\epsilon_*=6d_*=(21-6\sqrt{11})/10<1/8\). Thus and for \(\epsilon=\epsilon_*\), (7) forces \(\delta=d_*\).

At this endpoint (1) forces \(t=0\), and \(6\delta\le D\le\epsilon_*=6\delta\). The six reserved deficits exhaust \(D\). Thus each sign has nine magnitudes 1 and three magnitudes \(r\). In the span of the nine positive unit eigenvectors and one eigenvector for \(r\), take a unit tensor \(v\) of rank at most two by the bundle conclusion. Its Rayleigh quotient is at least \(r\) and at most \(r\) by the Schmidt bound. Therefore \(Xv=rv\), and \(v\) is in a maximizing rectangle \(R\) obtained from its two Schmidt pairs. Use this choice of \(R\) in the compression argument. Now \(Lv=0\), so \(\|L\|_F^2\le3\delta\) since \(L^*L\preceq\delta I_R\). Replacing \(2\sqrt{\delta}\) in (4) by \(\sqrt{3\delta}\) makes the upper bound for (6) strictly smaller than \(2(1-(c-2x)^2)+\delta\), since \(c-2x>0\) and \(\delta>0\). At \(x=\sqrt{d_*}\) this last bound equals \(g\), contradicting (3). This excludes \(e\ge24-\epsilon_*\) including equality.

The feasible centered contractions form a closed and bounded set in a finite-dimensional space. The strict bound therefore holds for the attained maximum. The five-rectangle cyclic witness attains raw purity \(45\). In trace-one units the resulting interval is \([9/125,(469+6\sqrt{11})/6250)\). [Cyclic witness and local orbit certificate](https://github.com/the-omega-institute/trureturing-experiments/pull/2480)

## The strict rational bound \(781/16\)

The same rectangle argument can use two high-singular directions. The resulting normalized cutoff \(781/10000\) strengthens the cutoff above.

### Signed trace of a compression

Let \(Q=D+O\) be self-adjoint on a two-block orthogonal sum. The operator \(D\) is block diagonal, \(\|D\|_{\rm op}\le k\), and \(O\) has off-diagonal block \(U\) and zero diagonal blocks. If \(k\ge \|U\|_{\rm F}/\sqrt2\), then
\[
\sigma_1(Q)+\sigma_2(Q)\le 2k+\sqrt2\,\|U\|_{\rm F}.
\]
Choose two orthonormal eigenvectors of the self-adjoint operator with the largest absolute eigenvalues, and let \(S\) be the signed sum of their rank-one projectors, using the signs of the corresponding eigenvalues. At a zero eigenvalue use either sign \(\pm1\). Then \(\operatorname{tr}(SQ)=\sigma_1+\sigma_2\) and \(\|S\|_{\rm F}^2=2\). Write \(b=\|S_{12}\|_{\rm F}\in[0,1]\). The off-diagonal trace is at most \(2b\|U\|_{\rm F}\). For the diagonal trace the original two Rayleigh quotients give \(2k\). Using the nuclear norms of the two diagonal blocks of \(S\) gives \(2k\sqrt{2-2b^2}\), since each block has rank at most two and their squared Frobenius norms sum to \(2-2b^2\). If \(b\le1/\sqrt2\), the first diagonal estimate proves the result. Otherwise use \(\sqrt{2-2b^2}\le2-\sqrt2 b\), whose two sides are nonnegative and whose squared difference is \((2b-\sqrt2)^2\). The combined upper bound is then nonincreasing in \(b\) by the hypothesis, so its value at \(1/\sqrt2\) suffices.

### Two directions in the complement of the rectangle

Assume \(e=\operatorname{tr}X^2\ge24-\epsilon\) with \(\epsilon=3/16\). The sign-count argument gives a 24-dimensional invariant subspace \(Z\) with twelve magnitudes at least \(1/2\) on each sign. To see that the count still applies, orient the smaller sign to be negative, with mass \(m\ge12-\epsilon/2\). This forces twelve negative magnitudes, each at least \(1-\epsilon/2\). The sum of \(|\lambda|(1-|\lambda|)\) is at most \(\epsilon\). The other side has large magnitudes with total deficit at most \(2\epsilon\), and small magnitudes with total mass at most \(2\epsilon\). Since \(12-5\epsilon/2>11\) and \(12+2\epsilon<13\), its large count is twelve. Denote the leftover nonnegative eigenvalue by \(t\), so \(t\le3/8\).

Let \(r\) be the largest absolute rectangle coefficient, \(\delta=1-r^2\), and \(D_Z\) the sum of the squared deficits on \(Z\). The rank-two incidence and spectral reserve give \(6\delta+t\le D_Z\le3/16+t^2\). Thus \(t(1-t)\le3/16\). It follows that \(t\le1/4\) and \(t^2\le t(1-t)/3\). Put \(s=1/4-6\delta\). We have \(\delta\le1/32\) and \(D_Z-4\delta\le s\). The two largest squared deficits sum to at most \(s\), since any two omissions leave at least four of the six reserved deficits.

Use the maximizing rectangle \(R\), the two side spaces with direct sum \(H\) of dimension 12, and the interior space \(N\) of dimension 9. Set \(T=P_NX|_H\) and \(Q=P_HX|_H\). The coupling from \(H\) to \(R\) vanishes. Since \(\operatorname{codim}Z=1\), the intersection \(H\cap\ker T\cap Z\) has dimension at least two. On it the action of \(X\) equals that of \(Q\). The sum of squared norms on two orthonormal vectors in the intersection is at least \(2-s\), by the projection trace bound on \(I-X^2\) restricted to \(Z\). Hence \(\sigma_1(Q)^2+\sigma_2(Q)^2\ge2-s\).

Write \(x=\sqrt{2\delta}\in[0,1/4]\) and let \(k\) be the larger of the two skew-block norms in the diagonal of \(Q\). The off-diagonal block of \(Q\) has Frobenius norm at most \(2\sqrt\delta\). Each singular value of \(Q\) is at most one. For \(0\le u\le1/4\), \(\sqrt{1-u}\ge1-7u/13\) by squaring, so \(\sigma_1(Q)+\sigma_2(Q)\ge2-7s/13\). If \(k<x\), the block triangle bound gives \(\sigma_1+\sigma_2<2(1+\sqrt2)x\le5/4\), contradicting \(2-7s/13\ge97/52\). Thus \(k\ge x\), so the signed trace estimate applies. It gives
\[
k\ge1-\frac7{26}s-x
\ge\frac{305}{416}+\frac{31}{52}\left(\frac14-x\right),
\]
where the second inequality follows by substituting \(s=1/4-3x^2\) and completing the square.

### Contradiction from the remaining product direction

Take the unit product vector in \(Z\) from the weighted contraction argument for the two rectangles. The signs of the Rayleigh quotient give squared image norm at least \(\sqrt{(1-p)(1-q)}\), where \(p,q\) are the largest deficits on the two signs. Here \(p+q\le s\), so this is at least \(1-7s/13\). Weighted leakage bounds the same squared norm by \(\delta+2(1-k^2)\).

The lower bound minus the upper bound equals \(2k^2-59/52+(29/26)x^2\). The tangent lower bounds for the two squares at \(305/416\) and \(1/4\) give
\[
2k^2-59/52+(29/26)x^2\ge
\frac{881}{86528}+\frac{6439}{5408}\left(\frac14-x\right)>0.
\]
This contradiction excludes the entire range \(e\ge24-3/16\). The feasible set is compact. Thus the attained normalized purity maximum belongs to \([9/125,781/10000)\).

## A tighter deficit estimate

The same two compression directions give the strict normalized cutoff \(12201613/156250000\). Put \(x_0=127/500\) and \(\epsilon_0=3x_0^2=48387/250000\), and suppose that \(e\ge24-\epsilon_0\). The preceding sign count still gives twelve large magnitudes on each sign and a leftover \(t\le2\epsilon_0\), since \(12-5\epsilon_0/2>11\) and \(12+2\epsilon_0<13\). The sum of the squared deficits on the large subspace \(Z\) satisfies \(D_Z\le\epsilon_0+t^2\). Each magnitude on \(Z\) exceeds \(3/4\), by \(1-\epsilon_0-(2\epsilon_0)^2>9/16\). The rank-two incidence bound implies there are three such magnitudes at most \(r\) on each sign.

Reserve \(\delta=1-r^2\) at the six selected indices as before. The positive excess on a selected magnitude \(a\) is \((r+a)(r-a)\ge(3/2)(r-a)\). At all other positive indices it is \((1+a)(1-a)\ge(3/2)(1-a)\). On the negative sign the linear deficit is at least \(3(1-r)\). The positive linear deficit exceeds the negative one by \(t\), so \(D_Z\ge6\delta+3t/2\). Hence
\[
6\delta+t(3/2-t)\le\epsilon_0<2/9.
\]
This gives \(t<1/6\) by monotonicity on \([0,2\epsilon_0]\) and \(t^2\le(\epsilon_0-6\delta)/8\). Set
\[
x=\sqrt{2\delta},\qquad a_0=x_0^2,\qquad A=19/8,\qquad
s=a_0+A(a_0-x^2),\qquad S=27a_0/8<1/4.
\]
Then \(0\le x\le x_0\) and \(D_Z-4\delta\le s\le S\). Dropping two indices leaves at least four reserved deficits, so the largest two deficits on \(Z\) sum to at most \(s\). Dropping one leaves at least five, so every individual deficit on \(Z\) is at most \(s-\delta\).

Choose a two-dimensional subspace of \(H\cap\ker T\cap Z\). On this subspace every unit vector has squared image norm under \(Q\) at least \(1-s+\delta\). The maximum-minimum formula for singular values therefore bounds each of the two leading squared singular deficits by \(s-\delta\). Their sum is at most \(s\) by the same projection trace bound as above. For \(0\le u\le1/4\), squaring proves \(\sqrt{1-u}\ge1-u/2-u^2/5\). Consequently
\[
\sigma_1(Q)+\sigma_2(Q)\ge2-s/2-s(s-\delta)/5.
\]
If \(k<x\), the block triangle bound would give \(\sigma_1+\sigma_2<5x_0<2-S/2-S^2/5\). Thus \(k\ge x\), and the signed trace estimate yields \(k\ge1-x-s/4-s(s-\delta)/10\).

On the remaining unit product direction, write \(p,q\) for the largest squared deficits on each sign of \(Z\). Then \(p+q\le s\) and \(p,q\ge\delta\). Set \(h=1-(p+q)/2\ge3/4\) and \(b=(p-q)/2\). The spectral lower bound is \(\sqrt{h^2-b^2}\ge h-b^2/h\), by rationalizing the difference from \(h\). It is therefore at least \(1-s/2-(s-2\delta)^2/3\). The weighted leakage upper bound \(\delta+2(1-k^2)\) implies
\[
2k^2-1-s/2-\delta-(s-2\delta)^2/3\le0.
\]

Put \(z=x_0-x\), \(y=a_0-x^2\), \(k_0=1-x_0-a_0/4-a_0^2/20\) and \(L=1-2x_0(A/4+(2A+1/2)S/10)\). Here \(0\le y\le2x_0z\) and \(y\le a_0\). The derivative of \(s(s-\delta)\) in \(y\) is \(A(s-\delta)+(A+1/2)s\le(2A+1/2)S\). This gives \(k\ge k_0+Lz\). The identities \(s/2+\delta=a_0+(A-1)y/2\) and \(s-2\delta=(A+1)y\), together with \(y^2\le a_0y\), lower-bound the left side of the preceding inequality by
\[
2k_0^2-1-a_0+
\left[4k_0L-2x_0\bigl((A-1)/2+(A+1)^2a_0/3\bigr)\right]z.
\]
The constant and the coefficient of \(z\) are positive by exact rational evaluation. This excludes \(e\ge24-\epsilon_0\) and places the attained normalized maximum in \([9/125,12201613/156250000)\).

## Exact replay

The replay checks the cohomology-ring calculation over \(\mathbb F_2\), the block entry identities, the scalar comparisons for the quantitative cutoffs, and the five-rectangle lower witness.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-strict-gap.py
~~~
