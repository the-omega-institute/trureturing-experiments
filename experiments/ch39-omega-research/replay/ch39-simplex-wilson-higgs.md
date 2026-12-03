# Simplex locality and the mixed Wilson–Higgs response on the nineteen-site shell

On the four original fixed-face configurations, a single Higgs-dressed triangle can give either sign of the connected response. At fixed pure marginals the response is unique, and uniform pure marginals force zero. If the common vertex Higgs field is included in the state sum, two triangle-local factors give opposite connected responses with identical pure generating functions and one common counting measure. The calculation is a written finite-state proof with exact replay and Arb intervals. [Predecessor and four-state construction](https://github.com/the-omega-institute/trureturing-experiments/blob/efe6d14b04d630d0c1941c20fa618bddf83a0dba/experiments/ch39-omega-research/replay/ch39-common-action-wilson-higgs-response.md)

## Geometry, clocks and gauge orbits

Use the nonnegative integer sector of the sphere of squared radius $867$ and retain chords of squared length at most $804$. The two tetrahedra are $PABC$ and $PABD$, with $(P,A,B,C,D)=(11,0,9,2,4)$ in lexicographic order. Their coordinates are $(17,17,17),(1,5,29),(13,23,13),(5,1,29),(7,17,23)$. The oriented six-volumes in the displayed order are $352,-624$. Thus the interiors are on opposite sides of $PAB$ and the tetrahedra meet precisely on that face. The full metric shell has $19$ sites, $135$ retained edges and $529$ retained triangles. [Shell definition](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/omega-unification/en/ch01-behrend-shell-and-frequencies.md#def-ou-ch01-behrend-shell)

Keep the predecessor's $U(1)_{6Y}$ clock assignment. In the patch, $A\to B$ carries $e^{ip}$ and $C\to B$ carries $e^{iq}$. Reverse links carry their inverses. Write $\cos\theta_d=1-d/1734$ and $(p,q)=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\gamma_{11431}$ at the actual 11431st positive zeta zero. The certified intervals for $\cos p$ and $\cos q$ are $(-0.661275,-0.661274)$ and $(-0.668613,-0.668612)$. In particular, $PABP$ sees the nontrivial $p$ clock. Both clocks and the geometry enter the common baseline. This calculation uses the scalar clock characters supplied in the predecessor. The full quaternion-clock propagation and selection of the finite field configurations remain dynamical inputs. [Clock definitions](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/omega-unification/en/ch02-quaternion-clocks-and-haar-zeros.md)

Let $\mathsf i=\operatorname{diag}(i,-i)$ and keep color links trivial and fermions zero. The weak links $A\to C$ and $B\to D$ have values $\mathsf i$ and $-x\mathsf i$, respectively, with all other forward weak links trivial. $H=e_2=(0,1)^{\mathsf T}$ is supported at $C$ for $y=+1$ and at $D$ for $y=-1$. Write $h_v=H_v^\dagger H_v$. The sources are $X=\frac12\operatorname{Re}\operatorname{tr}(W_L W_R)=x$ for the weak loops $W_L=U_{PACP}$ and $W_R=U_{PBDP}$, and $Y=h_C-h_D=y$. The gauge action on a link matrix in loop-multiplication convention is $U_{uv}\mapsto g_uU_{uv}g_v^{-1}$. The weak part of a based loop transforms by conjugation, and $H_v\mapsto a_v^3g_vH_v$ under the weak transformation $g_v$ and the normalized hypercharge phase $a_v$. Reversal takes the adjoint of a link.

Here is the full classification of restrictions of local gauge-invariant functions on the four states. The span statements are over $\mathbb R$ for real observables and over $\mathbb C$ for complex observables.

| Support and fields | Complete algebra of restrictions |
| --- | --- |
| Gauge fields on either tetrahedron | Constants |
| Higgs fields alone | Functions of the indicated site norms, which generate $\operatorname{span}\{1,y\}$ if either apex lies in the support |
| Joint fields on $PABC$ | $\operatorname{span}\{1,y\}$ |
| Joint fields on $PABD$ | $\operatorname{span}\{1,y,x\mathbf 1_{y=-1}\}$ |
| Joint fields on the fixed shared face $PAB$ | Constants |

For the right tetrahedron use the constant weak transformation $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ at $P,A,B,D$. It conjugates $\mathsf i$ to $-\mathsf i$ and leaves the identity links and all the hypercharge and color data intact. It changes $x$ in the right restriction with $H_D=0$. With $H_D=e_2$ the dressed loop based at $D$ distinguishes the signs because
\[
\operatorname{Im}(H_D^\dagger U_{DPBD}^{\rm weak}H_D)=x\mathbf 1_{y=-1}.
\]
The norm $h_D$ distinguishes the inactive from both active orbits. Any transformation between the right gauge representatives has equal weak matrices at the four vertices, since the $P$-star is the weak identity. Thus a conjugation flipping the diagonal generator exchanges its eigenlines, and a hypercharge phase cannot restore $e_2$. On the left, $x$ is absent and $h_C$ distinguishes the two restrictions. Higgs-only orbits are classified by norms because the vertex gauge group acts transitively on the unit sphere in the doublet independently at each vertex. In particular all gauge-covariant bond norms on the original profiles reduce to the sum of the endpoint norms.

Across the shared face the two sides must use the same transformation at each face vertex. The abelian component on $PAB$ transforms jointly, and weak identity links require $g_P=g_A=g_B$ when preserving their representative. Extending the right-hand $J$ to the left while preserving its weak identity star would also conjugate the marked left link. The left representative would change, in agreement with the gauge-invariant distinction made by $X$ on the union. Quotienting the two tetrahedra by independent face-frame rotations would lose this distinction.

## Fixed boundary and minimum support

Assume positive common counting on the four representatives and a product of positive, gauge-invariant factors on simplices of the patch. Every factor belongs to one of the two tetrahedra and restricts according to the table. The resulting unnormalized matrix $w(x,y)$ therefore satisfies $w(-1,+1)=w(+1,+1)$. Conversely an arbitrary positive matrix with this equality is realized by a function of the two right-hand invariants on the single face $PBD$ with constant remaining factors. If $p_+=\Pr(Y=+1)$ and $\mu=\mathbb E[X]$, the equality gives
\[
\mathbb E[XY]=-\mu,\qquad
\partial_j\partial_t\log \mathbb E[e^{jX+tY}]\big|_{0}
=\operatorname{Cov}(X,Y)=-2p_+\mu.
\]
Any two actions in this fixed-support class with the same pure marginals give the same joint table. Both uniform marginals give the uniform joint table.

For explicit strictly positive factors define, for a weak loop $W$ and a doublet $H$ at its base point,
\[
\Gamma(W,H)=\frac{2\,\operatorname{Im}(H^\dagger WH)}{1+(H^\dagger H)^2},
\qquad f(W)=\left(1-\left(\tfrac12\operatorname{Re}\operatorname{tr} W\right)^2\right)^2 .
\]
They obey $|\Gamma|\le1$ and $0\le f\le1$. At each marked triangle $f=1$, and near the weak identity $f=O(\|F\|^4)$ for weak curvature $F$. Thus the negative logarithms of the positive factors below leave the local gauge quadratic form about identity intact, for all Higgs backgrounds. For $s\in\{-1,1\}$ put the factor $1+s f(U_{DPBD})\Gamma(U_{DPBD},H_D)/2$ on $PBD$. Multiply by the common Gibbs weight $\exp(-S_0)$ of the predecessor's real baseline expression. Its restriction is constant on the original four states, so the normalized mixed response is $-s/4$, with $\mathbb E[X]=s/4$ and $\mathbb E[Y]=0$. This uses a single local deformation and two distinct actions.

A vertex or edge cannot detect $x$ in a gauge-invariant way on the fixed four states. Tree gauge makes its weak link the identity, and at most one endpoint has a nonzero doublet, whose orientation is removable. Thus at least one triangular face is necessary for nonzero connected response, and $PBD$ attains the minimum. With prescribed *uniform* marginals, any nonzero response requires violating the $y=+1$ column equality. For fixed data this requires a joint interaction spanning the two tetrahedra. Within their union at least four vertices are necessary. On at most three vertices there is either no cycle containing $BD$, or its third vertex is $P$ or $A$ and there is no active $H_C$ or left mark. A tree carrying a single Higgs field has only its norm as field data after gauge. Four vertices suffice, since the weak loops $ACBA$ and $ABDA$ at $A$ yield product $xI$, and $2h_C-1=y$. A four-vertex joint factor $1+\frac{s}{2}(2h_C-1)\frac12\operatorname{Re}\operatorname{tr}(U_{ACBA}^{\rm weak}U_{ABDA}^{\rm weak})$ on the four configurations gives $\operatorname{Cov}(X,Y)=s/2$ with both marginals uniform. This last interaction crosses the cells.

## Gluing over an existing Higgs variable

Now leave the original AF-GUT vertex field $H_P$ free. All link representatives, including those on $PAB$, and the Higgs fields away from $P$ are as before. Keep a common frame for the two tetrahedra and give each of the representatives $H_P=ie_2,0,e_1$ unit mass, at each exterior $(x,y)$. The old four states are included at $H_P=0$. Under gauge transformations these are representatives of conditional gauge orbits of the full data. They are distinct because $z=\operatorname{Im}(H_P^\dagger W_LH_P)$ takes values $-1,0,+1$. Equivalently one can saturate the representatives by simultaneous vertex gauge transformations and count the resulting orbits once. Glue by equality of the actual shared field in the common frame and sum once over its allowed values. AF-GUT already assigns a doublet to each vertex. The choice of the three-state conditional domain and its counting is a model assumption. The exterior faces of the two-tetrahedron union contain every vertex and edge of the patch, so full Dirichlet data would fix $H_P$. The sum below is for partially prescribed boundary data. [AF-GUT master connection and vertex field](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection)

Use the same real expression $S_0$ as above, with the shared face, edges and vertices counted once. It factors by support. One can assign half of each common term to each tetrahedron. The Regge contribution is fixed by the geometry and can be split in the same product. Changing $H_P$ leaves all gauge terms intact. The $P$-star has squared lengths $544,68,544,136$, so the weak and abelian matrices on these edges are trivial. The real overlap of $H_P=e_1$ or $ie_2$ with the occupied apex $e_2$ is zero. Accordingly the bond terms increase by four and the potential $(h_P-1)^2$ decreases by one. Relative to the $H_P=0$ baseline, the three Gibbs weights are $(e^{-3},1,e^{-3})$. This computation also keeps the common Weyl stiffness, including the ratio $3/8$ of the predecessor.

Put $m(h)=4h/(1+h^2)-1$ and use the two local factors
\[
K_L=1+\tfrac12 m(h_C) f(W_L)\Gamma(W_L,H_P),\qquad
K_R^{\,s}=1-\tfrac{s}{2} f(W_R)\Gamma(W_R,H_P).
\]
They use the faces $PAC$ and $PBD$. Their gauge invariance is pointwise, including under every allowed change of the common face frame. On nonnegative $h$ one has $|m(h)|\le1$, so both factors lie in $[1/2,3/2]$ on all such field data. On the finite configurations they are $1+yz/2$ and $1+sxz/2$, since the contractions of $W_L,W_R$ have imaginary parts $z,-xz$. The choice of the coefficients $1/2$ gives positive factors without reference to measured data. The two models have actions $S_0-\log K_L-\log K_R^{\,s}$, using the same counting measure, same base action and same left factor. The right factor changes with $s$.

Write $b=e^{-3}$. Explicitly summing the three allowed fields produces the following unnormalized relative weight and normalized response:
\[
\begin{aligned}
w_s(x,y)&=1+b(1+y/2)(1+sx/2)+b(1-y/2)(1-sx/2)
         =1+2b+\tfrac{s b}{2}xy,\\
G_s(j,t)&=\cosh j\cosh t+s\frac{b}{2(1+2b)}\sinh j\sinh t,\\
\operatorname{Cov}_s(X,Y)&=s\frac{b}{2(1+2b)} .
\end{aligned}
\]
The modulus is in $(0.02263925,0.02263926)$. At fixed $(y,z)$, summing over $x$ gives the weight $2b_z(1+yz/2)$, with $b_0=1$ and $b_{\pm1}=b$. Hence the full pure Higgs profile law agrees, including the profile at $P$. Summing over $(y,z)$ gives the uniform pure gauge law. For the probe $\cos(p)X$, the response is multiplied by the certified nonzero clock cosine. Fixing $z=0$ in these same two actions restores the uniform law and zero mixed response.

With this balanced conditional counting and base action, a change on the left side alone leaves all weights independent of $x$. A change on the right alone still gives equal marginal weights in the $y=+1$ column. In that column $H_D=0$, and a constant weak $J$ and hypercharge phase $a=i$ pair the right restrictions at $(x,z)$ and $(-x,-z)$. In the Higgs representation $a^3J=-iJ$ exchanges $e_1$ and $ie_2$ and fixes zero. The baseline weights of the paired values agree. Consequently one changed triangle on each side is sufficient and, for this baseline and conditional domain, necessary for a nonzero response with both pure marginals uniform. Conditional on $z$, the two source variables are independent with means $sz/2$ and $z/2$. Their marginal covariance is the covariance of these conditional means under the common law of $z$.

## Shell symmetry and reflection positivity

The full metric automorphisms of the enumerated shell are the six coordinate permutations. The replay checks this by fixing four affinely independent anchors, enumerating their images with matching distance fingerprints and extending by the vector of distances to those images. All six maps preserve the scalar clock assignments. The stabilizer of the unordered pair of tetrahedra is trivial even before field labels are imposed. Indeed any such permutation preserves the common face, whose three vertices belong to distinct coordinate orbits. Fixing $A=(1,5,29)$ forces the coordinate permutation to be the identity. Reflection in $PAB$ cannot exchange the apices, since their distances from that plane have ratio $352:624$. Thus there is no face-reflection of this two-cell geometry to which the Euclidean reflection-positivity condition for exchanged halves applies.

Pointwise positivity of these Gibbs factors by itself gives no statement about Osterwalder–Schrader positivity of an AF-GUT completion. Reflection positivity alone also allows correlations of either sign between distinct observables. For an explicit finite reflection double, choose $z$ with probability $b_z/(1+2b)$ and on each of two identical sides independently draw $(x,y)$ given $z$ with probability $K_L(y,z)K_R^{\,s}(x,z)/4$. Reflection fixes $z$ and exchanges the two sides. For any test function of one side and $z$ the reflected quadratic form is the average of $|\mathbb E[F\mid z]|^2$, so it is nonnegative. The cross covariance $\operatorname{Cov}(X_{\mathrm{left}},Y_{\mathrm{right}})$ is $s\,\mathbb E[z^2]/4=s b/(2(1+2b))$. This is an abstract reflection double of the finite law. The two original tetrahedra retain their unequal geometry.

## Missing microscopic input

The predecessor varied a four-state multiplicity or used a two-cell mixed phase. The present counterexample uses common counting on explicit AF-GUT fields and separately gauge-invariant microscopic weights on faces, with no two-cell term in the action. Full Dirichlet gluing gives the fixed-boundary result. Allowing an existing shared field to fluctuate gives an independent unresolved choice of boundary domain and microscopic weight. In particular the AF-GUT functional must specify or derive its gauge-covariant conditional distribution of shared fields and the Wilson–Higgs dependence of each incident simplex kernel, including what enforces or selects the signed overlap after gluing. A derived positive transfer, if used to infer physics from the original phase functional, also needs a reconstruction relating it to that functional. A clock value and local quadratic stiffness alone leave these inputs undetermined.

This identifies an ambiguity for the finite gauge–Higgs matching test in Q1. The threshold matching, running and Higgs scales of Q1 remain open. The finite slice fixes fermions and geometry, leaving Q2's chiral family index, Q3's flavor and baryon selection, and Q4's continuum graviton and cosmological normalization open. All four still require derivation from a single physical action. [The four original questions](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

With Python and python-flint 0.9.0, run the following command inside the replay archive.

    python3 -B ch39-simplex-wilson-higgs.py

The program uses the pinned predecessor replay for the common geometry and clock convention, checks both Wilson products, the gauge conjugation and Higgs contractions, enumerates the metric automorphisms, and compares the finite sums in rational arithmetic as polynomials in $e^{-3}$. It uses Arb for the actual-zero clock and response enclosures. [Replay program](ch39-simplex-wilson-higgs.py) · [Expected output](ch39-simplex-wilson-higgs.json)
