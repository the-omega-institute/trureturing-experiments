# Exact distance from an anchored real five-by-five Gram to the purity maximizers

Let $R$ be a real symmetric positive semidefinite matrix on $\mathbb R^5\otimes\mathbb R^5$. Assume
$$
(x\otimes y)^\top R(x\otimes y)=\|x\|^2\|y\|^2
\quad\text{for all real }x,y,
\qquad Rv=5v,\qquad \|v\|=1.
$$
Equivalently $R=G^\top G$ for a real rectangular factor $G$ with $\|G(x\otimes y)\|^2=\|x\|^2\|y\|^2$ and the same anchor equation for $R$. Let $L$ be the sum of the five largest raw eigenvalues, counted with multiplicity, and set $q=(L-13)/3$.

Write $\mathcal M$ for the real symmetric PSD matrices $S$ with the same raw product readout and $\operatorname{tr}(S^2)=89$. Product coordinate readouts give $\operatorname{tr} R=\operatorname{tr} S=25$. Thus $R/25$ is a trace-one state with product coefficient $1/25$, and $\mathcal M/25$ is the actual purity-maximizing class by the registered sharp bound $89/625$. Every $S\in\mathcal M$ has raw eigenvalues $5,4^{[3]},2^{[4]},0^{[17]}$, with brackets indicating multiplicities. [Sharp purity][sharp] · [Equality spectrum][spectrum] · [Registration][purity-reg]

The attained squared minimum is
$$
\min_{S\in\mathcal M}\|R-S\|_{\rm F}^2
=\tfrac23(19-L)^2=6(2-q)^2,\qquad 0\le q\le 2.
$$
For the trace-one input $\rho=R/25$, put $\ell=L/25$. The attained squared minimum over trace-one targets is
$$
\min_{B\in\mathcal M/25}\|\rho-B\|_{\rm F}^2
=\tfrac23(19/25-\ell)^2=\frac{6(2-q)^2}{625}.
$$
The unit anchor is the same vector, with eigenvalue $1/5$ for the normalized state. The distance scales by $1/25$ and its square by $1/625$. Every nearest matrix shares the anchor. There is a unique nearest matrix for $q>0$, and at $q=0$ the nearest matrices form a full $4$-sphere. In particular the squared distances at $q=0$ are $24$ and $24/625$.

## Anchored coordinates

Choose a real SVD of the reshaped anchor, $v=\sum_i s_i e_i\otimes f_i$ with $s_i\ge 0$ and $\sum_i s_i^2=1$, and set $g_{ij}=G(e_i\otimes f_j)$. Each $g_{ij}$ has norm one. The anchor gives
$$
\sqrt{5}=\|Gv\|\le \sum_i s_i\le\sqrt{5}.
$$
Equality forces $s_i=1/\sqrt{5}$ and $g_{ii}=w=Gv/\sqrt{5}$ for every $i$. Indeed, the inner products of the unit $g_{ii}$ with the unit $w$ must all reach one. For $i\ne j$, the products $(e_i\pm e_j)\otimes(f_i\pm f_j)$ have squared image norm $4$. Their images are $2w\pm(g_{ij}+g_{ji})$. Adding the two norm equalities gives $g_{ij}+g_{ji}=0$. Thus in these paired coordinates $G$ kills the traceless symmetric tensors. With $W$ the $10$-dimensional antisymmetric subspace, $R$ preserves the orthogonal summands $\mathbb Rv$, $W$, and the $14$-dimensional traceless symmetric subspace, by symmetry and the anchor equation.

Set $R_0=5P_v+2P_W$, where $P_v$ projects onto $\mathbb Rv$. On products the two summands give $(x\cdot y)^2$ and $\|x\|^2\|y\|^2-(x\cdot y)^2$ in the common coordinate labels. Thus $D=R-R_0$ has zero product quadratic form and acts only on $W$. In $d_{ijkl}=D_{(i,j),(k,l)}$, this support implies alternation under the first-pair and last-pair swaps. The mixed $st$ coefficient of the product quadratic form at $(e_i+s e_k)\otimes(f_j+t f_l)$ is $2(d_{ijkl}+d_{ilkj})=0$, by symmetry of $D$. This gives alternation under the swap of slots $2,4$. These three swaps generate all permutations of the four slots.

Choose an orientation of the common coordinate space, with volume form $\mathrm{vol}_5$. The four-form with entries $2d_{ijkl}$ has a unique normal $n\in\mathbb R^5$ such that
$$
D=D(n),\qquad
D(n)_{(i,j),(k,l)}=\tfrac12\mathrm{vol}_5(n,e_i,e_j,e_k,e_l),
$$
where the $e_i$ in this expression denote the common coordinate axes. The map $n\mapsto D(n)$ is linear and injective since the five coordinate four-forms are a basis. In the paired oriented frame with last axis along $n$ when $n\ne0$, $D(n)$ exchanges three complementary pairs of unit wedges from the first four axes with signed coefficients of magnitude $\|n\|$. This follows by evaluating the entries on $ (e_i\otimes f_j-e_j\otimes f_i)/\sqrt{2}$. It kills the four wedges involving the last axis. Consequently $R$ has spectrum
$$
5,\ (2+\|n\|)^{[3]},\ 2^{[4]},\ (2-\|n\|)^{[3]},\ 0^{[14]}.
$$
PSD forces $\|n\|\le 2$, so the list is ordered and $L=13+3\|n\|$, including both endpoints. Thus $q=\|n\|$ and $\operatorname{tr}(R^2)=65+6q^2$. Conversely any $R_0+D(n)$ with $\|n\|\le 2$ has this spectrum, shares the anchor and is raw product-flat, since the four-form vanishes on the repeated vectors of the product readout.

## Global lower bound and full equality set

For $S\in\mathcal M$, write $S=P_1+2P_4+2P_8$ using its leading orthogonal spectral projectors of ranks $1,4,8$. For any rank-$k$ orthogonal projector $P$, put $p_i=\langle u_i,Pu_i\rangle$ in a descending eigenbasis $u_i$ of $R$. Then $0\le p_i\le1$ and $\sum_i p_i=k$. For $\lambda_{k+1}\le c\le\lambda_k$,
$$
\sum_{i\le k}\lambda_i-\operatorname{tr}(RP)
=\sum_{i\le k}(\lambda_i-c)(1-p_i)+\sum_{i>k}(c-\lambda_i)p_i\ge0 .
$$
At a strict gap choose $c$ in the open interval. Equality then forces $P$ to be the leading rank-$k$ projector of $R$, since the diagonal entries of an orthogonal projector give $\|Pu_i\|^2$.

For ranks $1,4,8$ the respective prefix sums are $5,11+3q,19+3q$. Hence $\operatorname{tr}(RS)\le 65+12q$ for the entire class, and
$$
\|R-S\|_{\rm F}^2=\operatorname{tr}(R^2)+89-2\operatorname{tr}(RS)
\ge 6(2-q)^2.
$$
For $q>0$, $S_*=R_0+(2/q)(R-R_0)$ has four-form normal of length $2$, so its spectrum, PSD and flatness put it in $\mathcal M$. In the common wedge eigenbasis exactly six eigenvalue differences have magnitude $2-q$, giving equality. For $0<q<2$ all three prefix cuts have strict gaps, so equality fixes the three projectors and hence $S$. At $q=2$ the distance is zero and $S=R$.

At $q=0$, $R=R_0$. The strict rank-one gap forces every nearest matrix to share $v$. Any maximizing matrix sharing $v$ has the same anchored coordinate description in the fixed paired bases. Its squared trace being $89$ is equivalent to its normal having length $2$, and every such normal gives a flat PSD maximizer. Each has squared distance $6\cdot2^2=24$ from $R_0$ by the spectrum of $D(n)$. The full fiber is therefore
$$
\{S\in\mathcal M:Sv=5v\}
=\{R_0+D(n):n\in\mathbb R^5,\ \|n\|=2\},
$$
in the paired coordinates. This is an injective affine image of the radius-two sphere $S^4$, with the two antipodal normal choices giving distinct matrices. The normalized fiber is obtained by dividing each matrix by $25$.

## Minimization over the registered orbit

Fix any $C\in\mathcal M/25$. The registered orbit theorem puts every normalized maximizer in $\{K^\top C K:K=P\otimes Q,\ P,Q\in SO(5)\}$. Conversely $K$ is orthogonal, takes $x\otimes y$ to $Px\otimes Qy$, and preserves the normalized product readout, PSD, trace and purity by conjugation. The orbit is therefore exactly the comparison class. The same attained minimum and minimizing matrices apply to this orbit objective. The uniqueness statement refers to the resulting matrices and permits distinct parameter pairs in a stabilizer coset. [Maximizer orbit][orbit] · [Registration][orbit-reg]

## Exact rational replay

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-anchored-distance.py
~~~

The standard-library replay constructs matrices via their rational four-form kernels. It checks every product polynomial coefficient, the anchor using the rational vector $\sqrt{5}v$, an exact spectral annihilator, and the traces of the associated spectral projectors. It verifies the raw and normalized readouts and distances at $q=0,1/2,1,2$, including two distinct local frame rotations that move the actual anchor. Three distinct $q=0$ targets include a rational off-axis normal and an antipodal pair. The raw squared distance between the antipodal targets is $96$. At $q=1$, the opposite fixed reference gives raw squared distance $54$, whereas the orbit minimum is $6$. The replay ends with `R90_ANCHORED_DISTANCE_REPLAY_OK`.

The finite replay checks the explicit witnesses. The universal distance and sphere identification use the written proof and the pinned registered results above. Exact real product flatness and the eigenvalue-five anchor are both premises. The contraction-pencil spectral cap is a separate estimate with different hypotheses.

[sharp]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L451
[spectrum]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L412
[purity-reg]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/Reg/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean
[orbit]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/D5/S3/Quantum/Information/GramGeometry/FiveByFiveMaximizerOrbit.lean#L313
[orbit-reg]: https://github.com/the-omega-institute/trureturing/blob/33d45c90f21de594ef33f8d7613b93cfd36b3cc5/Reg/D5/S3/Quantum/Information/GramGeometry/FiveByFiveMaximizerOrbit.lean
