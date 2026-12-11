# Complex five-mode maximum

Let \(M\) be the maximum top-five raw eigenvalue sum over Hermitian PSD Grams \(G\) on \(\mathbb C^5\otimes\mathbb C^5\) with \((x\otimes z)^*G(x\otimes z)\le\|x\|^2\|z\|^2\) for all complex \(x,z\). The maximum is attained and satisfies
\[
12\le M<\frac{15+\sqrt{11027/50}}2.
\]
The exact maximum remains open.

## Reduction and fourth moment

The feasible set is closed and bounded because the coordinate products bound every diagonal entry by one and positivity bounds the operator norm by the trace. A top-five spectral truncation is below \(G\) in PSD order and retains the objective as its trace, including at a tie. Factor it as a Gram of five matrix modes \(A_i\), padding by zero. Row-major vectorization and \(z=\bar y\) give the cap \(\sum_i|x^*A_i y|^2\le\|x\|^2\|y\|^2\). Maximizing the complex linear combination of these readings on the unit sphere gives \(\|P(w)\|_{\rm op}\le\|w\|\), where \(P(w)=\sum_i w_i A_i\), and the implication reverses by the same dual norm identity.

Put \(\tau=\sum_i\|A_i\|_F^2\), \(X=P^*P\), \(D=\operatorname{tr}(X-X^2)\) on unit directions, \(S=\sum_i A_i^*A_i\), and \(R=\sum_i A_i A_i^*\). Since \(0\le X\le I\), \(D\ge0\). For Haar unit complex \(w\), \(\mathbb E(\bar w_i w_j\bar w_k w_l)=(\delta_{ij}\delta_{kl}+\delta_{il}\delta_{kj})/30\). Coordinate phases kill unbalanced monomials, and the normalized independent complex Gaussian squares have the uniform simplex law, which gives the remaining moments. Expanding \(\operatorname{tr}X^2\), the first pairing gives \(\operatorname{tr}S^2\), and the crossed pairing gives \(\operatorname{tr}R^2\) by cyclicity. With \(\mu=\mathbb E D\), \(\Delta=\tau(15-\tau)\) and \(m(H)=\|H-(\tau/5)I\|_F^2\) for a Hermitian marginal of trace \(\tau\), the exact identity is
\[
30\mu=\frac25\Delta-m(S)-m(R).
\]
It gives \(\tau\le15\) and \(\mu\le\Delta/75\).

Fix unit \(w_0\). The homogeneous defect is \(\|w\|^2\operatorname{tr}X-\operatorname{tr}X^2\), of bidegree \((2,2)\). At \(w=\sqrt t\,w_0+\sqrt{1-t}\,v\), integration over the Haar unit sphere of \(w_0^\perp\) kills the terms with unequal numbers of \(v,\bar v\). The averaged defect \(q(t)\) is a polynomial of degree at most two that is nonnegative on \([0,1]\). Individual coefficients may have either sign. Its only possible factors in the expansion are \(t^2,t(1-t),(1-t)^2\). Under Haar \(w\), the variable \(t\) has density \(4(1-t)^3\) and the conditional complement direction is Haar after removing the common phase. Applying the two-node rule to \(1,t,t^2\) gives
\[
\mu=\frac{q(1)+24q(1/6)}{25},\qquad D(w_0)\le25\mu.
\]
The moments are \(1,1/5,1/15\). The extremal profile \(q(t)=(6t-1)^2/100\) has \(q(1)=1/4\) and mean \(1/100\). The strictly positive profiles \(q_\epsilon(t)=((6t-1)^2+\epsilon)/(4(25+\epsilon))\) have ratio \(q_\epsilon(1)/\mathbb E q_\epsilon=(25+\epsilon)/(1+\epsilon)\). At \(\epsilon=1/100\) this is \(2501/101\). The mixed coefficient in the basis \(t^2,t(1-t),(1-t)^2\) is negative, as a stress test for any coefficientwise shortcut.

## The spectral gap and the three tensor indices

Suppose \(\tau\ge U=(15+\sqrt{11027/50})/2\). Then \(373/25<\tau\le15\) and \(\Delta\le223/200\). Indeed, \(U(15-U)=223/200\) and \((373/25)(15-373/25)=746/625>223/200\). If there is no eigenvalue \(1/2\) in the pencil, the count \(r=\#\{\lambda(X)>1/2\}\) is constant on the connected unit sphere. The scalar rounding bound \(|s-\mathbf1_{s>1/2}|\le2s(1-s)\) on \([0,1]\) gives \(|r-\tau/5|\le2\mu\le223/7500\), hence \(r=3\). The left and right spectral projections are continuous and invariant under a phase change of \(w\). They give rank-three bundles \(F,E\) over \(\mathbb{CP}^4\) with \(F\simeq L\otimes E\) via the complex-linear pencil and the tautological line \(L\). Writing \(h=c_1(L)\) and \(c(E^\perp)=1+ah+bh^2\), the fourth-degree coefficient of the inverse total Chern class is \(a^4-3a^2b+b^2\). Its vanishing forces \((2b-3a^2)^2=5a^4\), so \(a=b=0\) by irrationality of \(\sqrt5\). Both \(c_1(E)\) and \(c_1(F)\) vanish, contradicting \(c_1(F)=c_1(E)+3h\). This uses the integral Chern classes, the cohomology ring \(\mathbb Z[h]/(h^5)\), and the Whitney sum formula. [Hatcher, Vector Bundles and K-Theory, chapter 3](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf#page=82)

The trilinear norm formulation is symmetric in the three indices. Conjugating the first input in \(x^*P(w)y\) identifies it with an unrestricted independent complex unit vector. Each choice of coefficient index therefore defines a linear \(5\)-by-\(5\) contraction pencil with the same \(\tau\). Its two matrix marginals are the single-index tensor marginals of those indices, up to transposition. For every choice of coefficient index the preceding obstruction supplies a half eigenvalue, so \(25\mu\ge1/4\) and \(\mu\ge1/100\).

For the original pencil let \(H=(\operatorname{tr}A_i^*A_j)_{ij}\), the coefficient marginal up to transposition. A permuted pencil puts \(H\) on a matrix side. The exact fourth-moment identity for that pencil now gives
\[
m(H)\le(2/5)\Delta-30/100\le73/500.
\]
For unit \(w\), pairing the trace-free \(H-(\tau/5)I\) with \(ww^*-I/5\) gives \(|\operatorname{tr}X(w)-\tau/5|\le\sqrt{73/625}<171/500\).

## Rounding at the half-eigenvalue direction

At a half-eigenvalue direction, let the other four eigenvalues be \(s_i\), put \(e_i=\min(s_i,1-s_i)\), and write \(E=\sum_i e_i\). The total defect on those four eigenvalues satisfies
\[
d=\sum_i e_i(1-e_i)\le \Delta/3-1/4\le73/600.
\]
Since \(e_i\le2e_i(1-e_i)\), we have \(E\le2d<1/2\). Also \(\sum_i e_i^2\le E^2\), so \(d\ge E(1-E)\). The function \(E(1-E)\) increases on \([0,1/2]\), and \((71/500)(1-71/500)>73/600\). Hence \(E<71/500\).

Rounding those four eigenvalues to zero or one gives a half-integer within \(E\) of the trace of \(X\) at this direction. The trace estimate then puts that half-integer at distance less than \((171+71)/500=121/250\) from \(\tau/5\). Every half-integer has distance strictly greater than \(121/250\) from every point of \((373/125,3]\). This contradicts \(\tau\ge U\) and proves the strict upper bound.

## Exact threshold crossing

Write \(B_{ab}=E_{ab}-E_{ba}\) and use the modes \(B_{23}+B_{45}, B_{12}, B_{13}, B_{14}, B_{15}\). Their product reading at bilinear inputs \((a,p),(b,q)\in\mathbb C\oplus\mathbb C^4\) is \(\|a q-b p\|^2+|p^T Jq|^2\), with \(J=\operatorname{diag}(J_2,J_2)\) and \(J_2\) having rows \((0,1),(-1,0)\). The available deficit equals the squared Hermitian inner product of the two full inputs plus \(\|p\|^2\|q\|^2-|p^*q|^2-|p^TJq|^2\). The latter is nonnegative by Bessel on the orthogonal, equal-length vectors \(p,J^*\bar p\), including \(p=0\). The disjoint supports give Gram spectrum \((4,2,2,2,2,0^{20})\), attaining 12.

For any integer \(N\ge2\), set \(s=(N+1)/(2N)\) and left-multiply all five modes by \(\operatorname{diag}(1,1,1,1,\sqrt s)\). This preserves the full complex cap. Their disjoint supports give Gram rank five and spectrum \((3+s,2,2,2,1+s,0^{20})\), with objective \(11+1/N\).

In the unit pencil direction \((\sqrt t,\sqrt{1-t},0,0,0)\), the \(1,2,3\) block is a skew matrix whose squared singular values are \(1,1,0\), and the \(4,5\) block has squared singular values \(t,st\). Thus \(X\) has spectrum \((1,1,t,st,0)\). It saturates the norm cap and has algebraic rank four for \(t>0\). The rank of the strict \(>1/2\) spectral projection is three immediately below and at \(t_0=N/(N+1)\), and four immediately above. At \(t_0\),
\[
D=\frac14+\frac{N}{(N+1)^2}.
\]
For \(N=999\), \(s=500/999\), \(t_0=999/1000\), and \(D=250999/1000000\). This family approaches the \(1/4\) defect floor at a genuine threshold crossing. The Gram rank, the algebraic rank of the directional pencil, and the rank of its threshold spectral projection measure distinct quantities.



## Exact replay

Run `python3 -IBS replay.py` from this directory. It checks the polynomial certificate and spectrum of the feasible witness, the coordinate product tests on its supporting plane, the Haar moments and quadrature arithmetic, the Chern polynomial identity, and the strict endpoint comparisons. The continuous cap, bundle construction and rounding arguments are proved above.

The corresponding real problem has exact maximum 19 and a complete maximizer classification. [Real sharp bound](https://github.com/the-omega-institute/trureturing-experiments/blob/97adfd4087bd646b9b84452fdae2eb722a693d3a/experiments/quantum-geometry/replay/flat-product-five-by-five-exact-prefix/README.md) · [Real maximizer orbits](https://github.com/the-omega-institute/trureturing-experiments/blob/1348fb3fe14f873e80b99923fd8a39098aa04fc0/experiments/quantum-geometry/replay/flat-product-five-by-five-maximizer-orbits/README.md)
