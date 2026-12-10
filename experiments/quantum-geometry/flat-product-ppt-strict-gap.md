# A strict upper bound for the full five-by-five PPT model

For every real symmetric Gram \(C\) on \(\mathbb R^5\otimes\mathbb R^5\) with flat real product readout and positive complex partial transpose, the maximum raw purity lies in
\[
\left[45,\frac{4899}{100}\right),
\qquad
\frac{4899}{100}=49-\frac{1}{100}.
\]
In particular, the centered spectrum \((+1)^{12},0,(-1)^{12}\) is impossible. More generally, every real centered contraction in this model has \(\operatorname{rank}(I-X^2)\ge3\). There are no support, cyclic symmetry, separability, or Schmidt-rank hypotheses.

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

Set \(\epsilon=1/100\) and suppose \(e=\operatorname{tr} X^2\ge24-\epsilon\). After changing sign if needed, the negative side has at most 12 eigenvalues. Since \(m\ge e/2\ge12-\epsilon/2\) and each magnitude is at most one, that side has exactly 12 eigenvalues, each of magnitude at least \(1-\epsilon/2\). At least ten negative magnitudes are at least \(1-\epsilon/6\). Otherwise the nine largest contribute at most nine and the last three contribute strictly less than \(3(1-\epsilon/6)\), contradicting the lower bound on \(m\). Also
\[
\sum_{\lambda\in\operatorname{spec}X}|\lambda|(1-|\lambda|)=2m-e\le\epsilon .
\]
On the positive side, magnitudes below \(1/2\) sum to at most \(2\epsilon\). For magnitudes at least \(1/2\), the sum of their deficits from one is at most \(2\epsilon\). The number \(h\) of positive magnitudes at least \(1/2\) satisfies \(h-2\epsilon\le m\le h+2\epsilon\), hence is exactly 12. Let \(g=4949/5000\). Each of the 24 magnitudes at least \(1/2\) is at least \(g\), since \(g(1-g)>\epsilon\) and \(t(1-t)\) decreases for \(1/2\le t\le1\). Their eigenvectors span a subspace \(Z\) on which \(\|Xz\|\ge g\|z\|\).

Use the projective bundle argument on the ten-dimensional negative subspace with \(a=1-\epsilon/6\). It gives \(R=A\otimes U\) of coefficient \(r\ge a\), so \(1-r^2\le \ell=\epsilon/3\). Keep \(B,V,H,N,D,T\) as above, now allowing the couplings to \(R\). The two diagonal blocks of \(D\) retain their forms \(J_A\otimes K\) and \(J\otimes J_U\). Let \(k=\max(\|K\|_{\rm op},\|J\|_{\rm op})\). Swapping second indices bijects the entries of the off-diagonal block with those of \(P_NX|_R\) up to sign. Consequently that block has Frobenius norm at most \(2\sqrt\ell\) by (1), and
\[
\|D\|_{\rm op}\le k+2\sqrt\ell .
\]
Choose a unit vector \(z\in H\cap\ker(T)\cap Z\), which has dimension at least \(12-9-1=2\). Its \(N\)-component under \(X\) is zero and its \(R\)-component has norm at most \(\sqrt\ell\) by symmetry and (1). Therefore
\[
g^2\le\|Xz\|^2\le(k+2\sqrt\ell)^2+\ell.
\]
Since \(\sqrt\ell<289/5000\) and \(g^2>(109/125+2(289/5000))^2+\ell\), this forces \(k>109/125\).

Exchange factors if necessary so that \(K\) has norm \(k\). Its skew normal form gives \(U'\subset V\) with the compression to \(R'=A\otimes U'\) equal, up to orientation, to \(kJ_A\otimes J_{U'}\). As before put \(W=U\oplus U'\) and \(L_0=W^\perp\). For \(X\) applied to \(A\otimes L_0\), output into \(E\otimes L_0\) is zero. Symmetry and second-factor alternation give
\[
\begin{aligned}
\|X P_{A\otimes L_0}\|_F^2
&=\|P_{A\otimes W}X P_{A\otimes L_0}\|_F^2
 +\|P_{B\otimes W}X P_{A\otimes L_0}\|_F^2\\
&=\|P_{A\otimes L_0}X P_{A\otimes W}\|_F^2
 +\|P_{B\otimes L_0}X P_{A\otimes W}\|_F^2\\
&=\|P_{E\otimes L_0}X P_{A\otimes W}\|_F^2\\
&\le 4(1-r^2)+4(1-k^2).
\end{aligned}
\]
The last step applies (1) to both rectangles, since \(A\otimes W=R\oplus R'\) and \(E\otimes L_0\) is orthogonal to both. The right-hand side is less than \(4(\ell+1-(109/125)^2)<g^2\). But \(A\otimes L_0\) intersects \(Z\) nontrivially, and the \(X\)-norm on a unit vector in that intersection is at least \(g\). This contradiction excludes \(e\ge24-1/100\).

The five cyclic rectangles have disjoint coordinate support, with four active vertices per rectangle and eigenvalues \(+1,+1,-1,-1\) on each. They attain raw purity \(45\). The feasible space of centered contractions is compact, so the strict upper bound applies to its attained maximum. In trace-one units this gives the interval \([9/125,4899/62500)\). [Cyclic packing and local orbit certificate](https://github.com/the-omega-institute/trureturing-experiments/pull/2480)

## Exact replay

The replay checks the cohomology-ring calculation over \(\mathbb F_2\), the block entry identities in product coordinates, the rational comparisons, and the five-rectangle lower witness. The vector-bundle obstruction and the spectral-rank arguments are given above.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-strict-gap.py
~~~
