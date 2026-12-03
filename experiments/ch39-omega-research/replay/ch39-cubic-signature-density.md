# Density-one cubic signature on the nineteen-site grounded shell

For the fixed charge $q=1$, the mirror-odd cubic on the full six-dimensional rotation character of the grounded shell has three positive and three negative eigenvalues at a natural density one of positive Riemann zeta ordinates, counted with analytic multiplicity. This result combines a written proof with a 256-bit interval witness at the first positive zero. The ordinate average used in the proof is unconditional. [Replay](ch39-cubic-signature-density.py) · [Fixed shell source][graph]

## Operator and signature

Use the nineteen sites from the fixed shell source and all 135 edges with squared chord length $d\le804$. The pinned graph returns a directed edge $(i,j)$ as a clock address $(a_{ij},b_{ij})$ and a primitive integral Berry pair $(u_{ij},v_{ij})$. Write $g_{ij}=(u_{ij}+i\sqrt3\,v_{ij})/\sqrt{u_{ij}^2+3v_{ij}^2}$. This includes the original sign on the $d=200$ edges. With $z=(U,V)$ on the unit two-torus, take
$$
H_{ji}(z)=-g_{ij}U^{a_{ij}}V^{b_{ij}},\qquad H_{ii}(z)=\deg(i).
$$
All remaining entries are zero. The off-diagonal entries use the original unit transport, and the diagonal is the unit-edge degree. The clock ray has zero initial phases and frequencies $\alpha=\theta_{724}-\theta_{244}$ and $\beta=\theta_{804}-\theta_{244}$, with $\theta_d=\arccos(1-d/1734)$ and $z(t)=(e^{i\alpha t},e^{i\beta t})$. [Exact Berry signs and clock addresses][graph] · [Original frequencies][clocks]

Let $R e_x=e_{r(x)}$ for $r(x,y,z)=(y,z,x)$ and let $P e_x=e_{s(x)}$ for $s(x,y,z)=(y,x,z)$. The pinned edge labels are invariant under $r$. Under $s$ the Berry pair changes to $(u,-v)$ and the clock address is preserved. The replay checks these identities over all directed edges with integer arithmetic. Thus $R$ commutes with $H(z)$, while $T=PK$ with $K$ coordinate conjugation satisfies $T H(z)T^{-1}=H(\bar z)$. This last comparison keeps $q=1$ throughout. In the edge phase the conjugation reverses both factors and the spatial reflection reverses the Berry factor once more.

Let $\omega=e^{2\pi i/3}$ and $C$ be the orthogonal projection onto $R=\omega$. There are six three-cycles of $r$ and one fixed site. For each three-cycle in $r$ order, the column $(1,\omega^{-1},\omega^{-2})/\sqrt3$ yields one vector of the orthonormal basis of $C$. Since $T^2=1$ and $TRT^{-1}=R^{-1}$, $T$ preserves $C$. Indeed $R(Tv)=T(R^{-1}v)=\omega Tv$ for $v\in C\mathbb C^{19}$. On that space define
$$
D(z)=\left.C\big(H(z)^3-T H(z)^3T^{-1}\big)C\right|_{C\mathbb C^{19}}.
$$
This Hermitian operator satisfies $T D(z)T^{-1}=-D(z)$. Each real eigenvalue $\lambda$ is paired with $-\lambda$ with equal multiplicity. Hence $\det D(z)\ne0$ implies inertia $(n_+,n_-,n_0)=(3,3,0)$, and in that case the determinant is negative.

Under a unitary frame change $S$, use $S H S^{-1}$, $S R S^{-1}$, and the antiunitary $S T S^{-1}$ together. The new projection is $S C S^{-1}$ and the restricted difference is unitarily conjugate to $D$. For a complex frame $S$, the matrix multiplying coordinate conjugation in the transformed $T$ is $S P\overline{S}^{-1}$. Thus the comparison is independent of the co-transforming frame. The witness and the density assertion are for the specified charge. A different charge prescription would use its own nonvanishing witness.

## First positive zero

With Python 3 and python-flint 0.9.0, run from the replay directory.

~~~sh
python3 -B ch39-cubic-signature-density.py
~~~

The script verifies the SHA-256 of the pinned graph source before using it. The same verified source can be supplied as a positional path. FLINT encloses the first positive critical-line zero and certifies that the total counts below $14.13$ and $14.14$ are respectively zero and one. Hence the enclosed critical-line zero is the first actual positive ordinate among all nontrivial zeros. The script inserts the ordinate ball into both clocks, cubes the full matrix, applies the conjugated reflection to that cube and then compresses to $C$. Complex ball arithmetic certifies
$$
-1.094595\times10^{-6}<\det D(z(\gamma_1))<-1.094594\times10^{-6}.
$$
This proves nonsingularity and the signature at $\gamma_1$, and supplies the nonvanishing input for the density proof. [FLINT-backed zero isolation][flintzero] · [Total zero count][flintcount] · [Replay](ch39-cubic-signature-density.py)

## Limiting measure and density

Let $G=\overline{\{z(t):t\in\mathbb R\}}$. This is a closed connected subgroup of the unit two-torus, hence a subtorus. Denote its probability Haar measure by $m_G$. For integers $(k,\ell)$ the ambient character $U^kV^\ell$ restricts to the constant one on $G$ exactly when $\nu=k\alpha+\ell\beta$ is zero. This follows by testing along the ray and then taking its closure. The proof therefore permits integer relations between the original clock frequencies.

For $X>0$, let $N(X)=\sum_{0<\gamma\le X}1$, counting each nontrivial zero by its analytic multiplicity. The empirical probability is
$$
\mu_X=\frac{1}{N(X)}\sum_{0<\gamma\le X}\delta_{z(\gamma)}.
$$
For fixed $\nu>0$, set $x=e^\nu>1$. The fixed-$x$ Landau formula and the ordinate transfer by Selberg's zero-density estimate give
$$
\sum_{0<\gamma\le X} e^{i\nu\gamma}
=-\frac{\Lambda(x)}{2\pi\sqrt{x}}X+O_x(X/\log X).
$$
Here $\Lambda(x)$ vanishes away from integer prime powers. Under RH the same formula follows directly from $x^{\rho-1/2}=x^{i\gamma}$ with error $O_x(\log X)$. Negative frequencies follow by conjugation. The right-inclusive convention for $N(X)$ is used throughout. By Riemann–von Mangoldt, $N(X)\sim X\log X/(2\pi)$. Dividing by $N(X)$ makes all fixed nonzero modes tend to zero, including modes with an order-$X$ Landau term. Zero modes integrate to one. The restricted ambient characters separate points of $G$ and their linear span is a dense subalgebra of continuous functions. Hence by Weyl's criterion $\mu_X$ converges weakly to $m_G$. [Ford–Soundararajan–Zaharescu, following (1.6)][fsz] · [Fixed-source ordinate formula and endpoint convention][landau]

The determinant $f(z)=\det D(z)$ is a finite Laurent polynomial on the torus, since conjugation sends each unit phase to its inverse. Its restriction is real analytic on the connected torus $G$ and the first-zero inequality makes that restriction nonzero as a function. Its zero set $Z$ has Haar measure zero. One can see this by parametrizing $G$ as a torus and writing the restricted Laurent polynomial as a polynomial in one circle coordinate after removing negative powers in that coordinate. At least one coefficient is a nonzero Laurent polynomial in the remaining coordinates. Inductively its zero set has measure zero. Outside that exceptional set the polynomial in the last coordinate has finitely many roots, so Fubini gives the claim. In dimension zero the nonzero value yields an empty zero set.

By continuity $Z$ is closed. Applying the closed-set bound for weak convergence gives $\mu_X(Z)\to0$. The multiplicity-weighted proportion with inertia $(3,3,0)$ consequently tends to one. The pushforward of $\mu_X$ by the continuous map $D$ also converges to the pushforward of $m_G$. For a fixed clock cut $B\subseteq G$ with $m_G(B)>0$ and $m_G(\partial B)=0$, $\mu_X(B)\to m_G(B)$ and the conditional clock measure converges to normalized Haar on $B$. The exceptional proportion inside the cut is at most $\mu_X(Z)/\mu_X(B)\to0$. More generally, any selection with positive lower density among the counted ordinates inherits the density-one signature by the same ratio bound on counts. A density-zero selection can require its own analysis.

## Gap and scope of the Q2 result

At $z(0)=(1,1)$, the reflected operator equals $H$ and $D=0$. The smallest absolute eigenvalue is continuous in $z$. Every fixed positive gap threshold therefore has a neighborhood of $(1,1)$ in $G$ on which the gap is smaller than that threshold. Every such neighborhood has positive Haar measure, so the open-set bound and $\mu_X(Z)\to0$ give positive lower density of invertible instances with arbitrarily small gaps, for each fixed threshold. Thus there is no uniform positive gap on the density-one set. The argument gives an asymptotic proportion for exact singularity and requires further estimates to give a rate for shrinking tolerances.

The signs above describe the finite shell cubic difference. Inertia $(3,3,0)$ has signature difference zero and zero-dimensional kernel. Original Q2 still requires deriving the physical grading, selecting the topological charge from the microphysical action and establishing a three-generation chiral index with mirror exclusion in the interacting four-dimensional theory. [Original Q2 and four-part benchmark][q2]

[graph]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shell-clock-holonomy.py
[clocks]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py
[landau]: https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-landau-ordinate-density-correction.md
[fsz]: https://arxiv.org/pdf/0805.2745v3#page=4
[flintzero]: https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.zeta_zero
[flintcount]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[q2]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L589
