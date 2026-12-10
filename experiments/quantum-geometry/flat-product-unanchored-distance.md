# Same-prefix distances without an eigenvalue-five anchor

Two real flat five-by-five Grams with the same leading-five spectral sum can have different distances to the purity-maximizer orbit. For a rational example, the shared raw prefix is \(69/4\). The anchored and unanchored raw squared distances are \(49/24\) and \(1\), respectively. Such pairs exist at every raw prefix \(13\le p<19\).

## Raw matrices and the full product cap

Work on \(\mathbb R^5\otimes\mathbb R^5\) with product coordinates \((i,j)\), \(1\le i,j\le5\). Write \(I\) for the identity, \(F\) for factor swap, and \(\Omega=\sum_i e_i\otimes e_i\). Define
\[
 B=I+\Omega\Omega^{\mathsf T}-F,\qquad
 D_{(i,j),(k,l)}=\epsilon_{ijkl},\qquad
 A_q=B+\frac q2D,\qquad S=A_2 .
\]
Here \(\epsilon_{ijkl}\) is the sign of the permutation \((i,j,k,l)\) of \((1,2,3,4)\), and is zero for every other tuple. Swapping the two index pairs is even, so \(D\) is symmetric.

On \(w=x\otimes y\), both \(\Omega\Omega^{\mathsf T}\) and \(F\) contribute \((x^{\mathsf T}y)^2\) to the quadratic form. The contribution of \(D\) vanishes by swapping \(i\) and \(k\) in the sum with factor \(x_i x_k y_j y_l\). Thus each \(A_q\), and each \(X=uI+(1-u)A_q\), has \(w^{\mathsf T}Xw=\|x\|^2\|y\|^2\) for all real \(x,y\). The 25 coordinate products give \(\operatorname{tr}X=25\).

The orthogonal decomposition into the line of \(\Omega\), the traceless symmetric tensors, and the alternating tensors gives \(B\) eigenvalues \(5,0,2\) on those summands. The alternating basis vectors are \(f_{ij}=(e_i\otimes e_j-e_j\otimes e_i)/\sqrt2\) for \(i<j\). The four \(f_{i5}\) and all symmetric tensors are killed by \(D\). In each of the pairs \((12,34),(13,24),(14,23)\), \(D\) exchanges the two alternating basis vectors with coefficient \(2\epsilon_{ijkl}\). The sum and difference of the pair give eigenvalues \(+2\) and \(-2\), with the order set by the sign. Consequently, for \(0\le q\le2\), \(A_q\) has ordered spectrum
\[
 5,\quad (2+q)^{[3]},\quad 2^{[4]},\quad (2-q)^{[3]},\quad 0^{[14]} .
\]
This proves positive semidefiniteness throughout the interval. If \(0<u\le1\), \(X\succeq uI\). The distinguished unanchored Gram \(R=(I+7S)/8\) is positive definite, with spectrum \(9/2,(29/8)^{[3]},(15/8)^{[4]},(1/8)^{[17]}\).

For any such PSD \(X\), take \(G=X^{1/2}\) and define the matrix pencil \(M_z\) by \((M_z)_{ij}=\langle z,G(e_i\otimes e_j)\rangle\). For all real coefficients \(z\) and product vectors \(x,y\), Cauchy–Schwarz and the product identity give
\[
 (x^{\mathsf T}M_z y)^2
 \le \|z\|^2\|G(x\otimes y)\|^2
 =\|z\|^2\|x\|^2\|y\|^2.
\]
The product readout therefore saturates the raw unit upper cap on all unit products. The pencil obeys the homogeneous cap in all coefficient directions, including the restriction to any orthonormal set of leading eigenmodes of \(GG^{\mathsf T}\). Dividing \(X\) by 25 gives a real trace-one state with product coefficient \(1/25\).

## Attainment over the full orbit

Let \(\mathcal M\) comprise all real PSD Grams with this raw product identity and \(\operatorname{tr}(T^2)=89\). The sharp purity, equality spectrum, and orbit results are stated for \(T/25\). They give sharp trace-one purity \(89/625\), raw target spectrum \(5,4^{[3]},2^{[4]},0^{[17]}\), and transitivity by independent \(P,Q\in SO(5)\). The product identity, PSD and squared trace are preserved by these conjugations, so \(\mathcal M\) is the full orbit of \(S\), which has this spectrum and product identity. [Sharp purity][purity] · [Equality spectrum][spectrum] · [Product orbit][orbit]

If \(P_j(T)\) is the leading \(j\)-dimensional spectral projector of a target \(T\), then \(T=P_1(T)+2P_4(T)+2P_8(T)\). For any symmetric \(X\), \(\operatorname{tr}(XP_j(T))\le p_j(X)\), the sum of its \(j\) largest eigenvalues. In an eigenbasis of \(X\), a rank-\(j\) orthogonal projector has diagonal weights in \([0,1]\) summing to \(j\), so their weighted sum is bounded by the top \(j\) sum. Equality at a strict gap forces the leading projector. Thus
\[
 \operatorname{tr}(XT)\le p_1(X)+2p_4(X)+2p_8(X).
\]
For \(X=uI+(1-u)A_q\), \(0\le u<1\), the joint eigenvectors of \(B,D\) order \(X\) and \(S\) simultaneously. In particular, \(S\) attains all three bounds, including when \(q=0\) and a leading projector can be chosen within a tied block. Because targets have the same squared trace, this proves that \(S\) attains the squared Frobenius minimum. If \(q>0\), the three gaps are \((1-u)(3-q),(1-u)q,(1-u)q\), all positive. Equality forces all three projectors, giving uniqueness of the minimizing matrix.

## Same-prefix families

For \(4/7\le t<1\) put \(R_t=(1-t)I+tS\). It has \(p_5(R_t)=5+14t\), \(\lambda_1(R_t)=1+4t<5\), and
\[
 d(R_t,\mathcal M)^2=\|R_t-S\|_F^2=64(1-t)^2
                    =\frac{16}{49}(19-p_5(R_t))^2 .
\]
Here \(\|S-I\|_F^2=89-2\cdot25+25=64\). At the same prefix \(p=5+14t\), the anchored \(A_{(p-13)/3}\) attains squared distance \(\tfrac23(19-p)^2\), since \(\|D\|_F^2=24\). The ratio of the two squared distances is \(24/49\). With \(t=7/8\) the anchored comparator is \(B+(17/24)D\). For the trace-one pair the prefix is \(69/100\), and the squared distances are \(49/15000\) and \(1/625\), in anchored and unanchored order.

For fixed \(p=13+3q_*<19\) with \(q_*\ge0\), put \(\Delta=19-p\) and use
\[
 0\le u\le\Delta/14,\qquad
 q_u=\frac{q_*+(8/3)u}{1-u},\qquad
 X_u=uI+(1-u)A_{q_u}.
\]
The upper endpoint is exactly where \(q_u=2\), and \(0\le q_u\le2\). These matrices have \(p_5(X_u)=p\) and \(\lambda_1(X_u)=5-4u\). Since \(B-I\) and \(D\) are Frobenius-orthogonal with squared norms \(40,24\), respectively,
\[
 X_u-S=-u(B-I)-(\Delta-8u)D/6,\qquad
 d(X_u,\mathcal M)^2=40u^2+\frac23(\Delta-8u)^2 .
\]
The norm of \(B-I\) follows from its eigenvalues \(4,1^{[10]},(-1)^{[14]}\). The orthogonality follows from the opposite \(D\) eigenvalues on the three pairs where \(B-I\) is scalar. The distance difference from \(u=0\) is \(-8u(4\Delta-31u)/3<0\) for \(0<u\le\Delta/14\), and the right derivative at zero is \(-32\Delta/3\). The minimum along this family occurs at \(u=2\Delta/31\), with value \(10\Delta^2/31\). In particular, at each such prefix there are strictly better unanchored Grams arbitrarily close to the anchored comparator.

## Exact replay

Run from the experiments repository root.

~~~sh
python3 -IOB experiments/quantum-geometry/replay/flat-product-unanchored-distance.py
~~~

The standard-library replay checks a full orthogonal joint eigenbasis, the 225 coefficients of the exact product polynomial for each witness, the rational Gram reconstruction underlying the square-root factor for the distinguished state, and ordered eigenvalues and squared distances at three prefixes. It also checks a distinct target using independent rational special-orthogonal factors. The projector argument proves the orbit minimum over the continuum. The optimization over all feasible Grams of a given prefix remains open here. The distance and feasibility argument above is written mathematics with finite rational replay.

[purity]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L451
[spectrum]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L412
[orbit]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveMaximizerOrbit.lean#L313
