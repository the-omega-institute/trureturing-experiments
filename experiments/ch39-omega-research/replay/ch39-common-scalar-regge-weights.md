# Scalar matter and the squared-edge norm in the flat Regge Gaussian

**Written derivation with exact arithmetic checks.** Fix the flat four-dimensional chain triangulation of Appendix H. The P1 scalar stiffness gives conductances $a^2(1,0)/\sqrt5$, and circumcentric finite volume gives $a^2(16,3)/(25\sqrt5)$, in short and long edge order. Both have the canonically normalized quadratic dispersion. Requiring a rotationally invariant quartic term in the same two-orbit stencil gives $3:1$. Its agreement with the rotated Regge transverse traceless stress test is conditional on assigning the same orbit weights to the squared-edge norm. [Appendix H](https://github.com/the-omega-institute/trureturing-books/blob/72dd1727dc652a3034ddb6350174484b0efdd8d5/books/omega-unification/en/appendix-h-regge-edge-norm.md#ou-regge-tt-edge-norm)

## One lattice and two scalar discretizations

Use $H=\mathbf 1^\perp\subset\mathbb R^5$, its inherited Euclidean metric, the orthogonal projection $P$ to $H$, and $v_i=Pe_i$. The lattice at spacing parameter $a>0$ is $aP\mathbb Z^5=aA_4^*$. Indeed the dual of $\mathbb Z^5\cap H$ in $H$ consists of the $x\in H$ with all $x_i-x_j$ integral, precisely $P\mathbb Z^5$. The basis $(v_1,\ldots,v_4)$ has Gram matrix $g=I-J/5$, with determinant $1/5$. The physical volume per lattice site is $V=a^4/\sqrt5$, and $\sum_i v_i=0$. Split each fundamental parallelotope into the 24 chains of partial sums of $av_1,\ldots,av_4$. Each simplex has volume $V/24$. The fifteen unoriented translation classes of edges have representatives $av_i$ and $a(v_i+v_j)$ for $i<j$, of squared lengths $4a^2/5$ and $6a^2/5$. Prefix differences give nonempty proper subsets of the generators, with complements reversing the step.

Take a real scalar or a multiplet with canonical kinetic form and constant self-adjoint internal squared-mass operator $B$. A constant positive internal kinetic metric can be whitened first, replacing the mass form by its conjugate in the canonical variables. The Euclidean action is $\frac12\int (|\nabla\phi|^2+\langle\phi,B\phi\rangle)\,dV_g$, with the Hermitian version for complex fields. Our convention for a lattice kinetic action is $\frac12\sum_{x,e} c_e|\phi_{x+e}-\phi_x|^2$ with one representative of each unoriented class and every site $x$. The off-diagonal stiffness between the endpoints is $-c_e$.

**P1 finite elements.** For a chain in order $i_1,\ldots,i_4$, put $\xi_j=(x_{i_j}-x_5)/a$ in the ambient coordinates of the point relative to the first vertex. The barycentric functions are $1-\xi_1,\ \xi_1-\xi_2,\ \xi_2-\xi_3,\ \xi_3-\xi_4,\ \xi_4$. Their gradients in $H$ are the successive coordinate differences around the cycle $5,i_1,i_2,i_3,i_4,5$, divided by $a$. The exact local stiffness is $V/(24a^2)$ times the five-cycle graph Laplacian. Each cycle bond has a short step, including the bond closing the chain since $\sum_{j=1}^4v_{i_j}=-v_5$. For a fixed edge step represented by a subset of size $r$ in the four basis directions, $(5-r)r!(4-r)!$ translated simplices contain that edge. There are $5-r$ positions for the consecutive block in the chain, $r!$ orders in the block, and $(4-r)!$ orders outside. The count is 24 for short steps ($r=1,4$) and 12 for long steps ($r=2,3$). The resulting conductances are

$$
(c_s,c_l)_{\rm P1}=(V/a^2,0).
$$


**Circumcentric finite volume.** Set $a=1$ temporarily and write $u_S=P\mathbf1_S$ for $S$ nonempty and proper, $k=|S|$. The bisector condition for the origin against $u_S$ is $x(S)=\sum_{i\in S}x_i\le k(5-k)/10$. These conditions suffice for every lattice vector. For $y=Pn\ne0$ with $n$ integral and $\min_i n_i=0$, decompose $y=\sum_j u_{S_j}$ using the nonempty nested positive integer level sets of $n$. The pairwise products are positive, since for $S\subseteq T$ they equal $|S|(5-|T|)/5$. Consequently $2x\cdot y\le\sum_j|u_{S_j}|^2\le |y|^2$, strictly in the second inequality when there is more than one level.

The resulting Voronoi cell is the convex hull of the permutations of $(2,1,0,-1,-2)/5$. These permutations satisfy the inequalities. For any linear objective, order its coefficients decreasingly and expand it as a constant multiple of $\sum_i x_i=0$ plus a sum of ordered prefix sums with nonnegative coefficients. The sorted permutation simultaneously maximizes all these prefixes, proving the convex hull identity. At a permuted vertex exactly the four prefix cuts are active. Together with the origin those cuts name exactly the five equidistant lattice sites. They form a chain simplex. Every order of the five generators gives such a simplex, and cyclically shifting the order translates the resulting vertex set, since the sum of the five steps is zero. Putting generator 5 last recovers the chains in the four lattice coordinates. Thus the geometric Voronoi facets used here are dual to edges of this very triangulation.

The facet of $u_S$ fixes the top $k$ coordinates in $S$, in every permutation within the two blocks. It is an orthogonal product of translated, centered permutohedra on blocks of sizes $k$ and $5-k$, each with spacing $a/5$ after restoring $a$. In $m$ coordinates the centered permutohedron of unit spacing is the zonotope $\sum_{i<j}[-(e_i-e_j)/2,(e_i-e_j)/2]$. Maximizing a generic ordered linear objective picks the sign of each pair and returns the permuted vector with entries $(m-1)/2,(m-3)/2,\ldots,-(m-1)/2$. The volume is the sum of the absolute maximal minors of the segment vectors, in Euclidean volume units. This follows by adding segments successively, since the added volume is segment length times the projected volume perpendicular to that segment. A full-rank selection of $m-1$ roots is a spanning tree. Cycles give dependence, and leaf elimination makes a tree an integral basis of $\mathbb Z^m\cap\mathbf1^\perp$, whose covolume is $\sqrt m$. Hence the volume is $\sqrt m\,m^{m-2}$, using the Prüfer code to count the trees and taking the one-point volume to be 1. It follows that

$$
|F_S|=\frac{a^3}{125}\sqrt{k(5-k)}\,k^{k-2}(5-k)^{3-k},
\qquad
|au_S|=a\sqrt{k(5-k)/5}.
$$

The two-point flux across $F_S$ uses the difference quotient along the orthogonal primal edge, so $c_{u_S}=|F_S|/|au_S|$. This gives

$$
(c_s,c_l)_{\rm FV}=\frac{V}{25a^2}(16,3).
$$

As a normalization check, the Voronoi cell is a union of facet pyramids with heights $|au_S|/2$. Thus $V=\sum_{\text{oriented facets}}c_e|e|^2/8$. The facet multiplicities are $10,20$, and the displayed conductances give $V$ in that identity. Dividing the kinetic forms by the same $V$ is the site-volume normalization. Multiplying all entries of a proposed Regge norm by one positive constant does not affect its rotated covariance.

## Equal continuum kinetic terms and different quartic terms

Let $s,l\ge0$ be relative short and long weights with $s+3l>0$, and define $A_i=p\cdot v_i$, $q=\sum_i A_i^2=|p|^2$, $R_4=\sum_i A_i^4$. Then $\sum_i A_i=0$. The site-volume-normalized, canonically matched Laplacian is

$$
K_a(p)=\frac{2}{a^2(s+3l)}
 \left[s\sum_i(1-\cos(aA_i))
       +l\sum_{i<j}(1-\cos(a(A_i+A_j)))\right].
$$

The long orbit gives $3q$ in the second moment. The fourth-moment identity used in Appendix H gives the fourth moment $3q^2-3R_4$ on the long orbit. Consequently

$$
K_a(p)=q-\frac{a^2}{12(s+3l)}
       \big[3lq^2+(s-3l)R_4\big]+O(a^4|p|^6).
$$

For every real $p$ the magnitude of the remainder is bounded by

$$
\frac{a^4}{360(s+3l)}
\left[s\sum_i |A_i|^6+l\sum_{i<j}|A_i+A_j|^6\right].
$$

For example, take the equal-length momenta $p=t(2,-2,0,0,0)$ and $p'=t(2,1,-1,-1,-1)$ in $H$. Their common $q$ is $8t^2$, and their $R_4$ difference is $12t^4$. The coefficient of $a^2t^4$ in $K_a(p)-K_a(p')$ is $-(s-3l)/(s+3l)$. It equals $-1$ for P1 and $-7/25$ for finite volume. The coefficient vanishes for all equal-length rays if and only if $s=3l$. At that ratio the normalized weights are $(1/2,1/6)$, the quartic term is $-a^2q^2/24$, and the same rays still give a sixth-order gap $-a^4t^6/6+O(a^6t^8)$. The dimensionless order-$(ap)^2$ term is common to every ratio. The order-$a^2$ correction to $K_a$ at fixed physical $p$ retains the displayed dependence, and disappears as $a\to0$.

## Internal masses and source readouts

With the Voronoi site mass, or with standard P1 mass lumping, the volume-normalized symbol is $K_a I+B$. A fixed eigenmass adds its squared mass to the inverse covariance while leaving the kinetic coefficients intact. Reading the covariance with a fixed internal source, or combining such readings with positive weights, gives a function of one variable,

$$
F(K_a(p)),\qquad F(k)=\int_{(0,\infty)}\frac{d\rho(b)}{b+k}.
$$

For an internal source $j$, the spectral measure of $B$ has masses $\|\Pi_b j\|^2$, with $\Pi_b$ the projection to the corresponding eigenspace. A positive weighted collection of spectra indexed by actual zeta zeros makes the sum of these positive measures. A nonzero source, a fixed positive mass gap and finite total weight give $F'(0)=-\int b^{-2}\,d\rho(b)<0$. More generally the finiteness of the inverse first and second moments suffices. For any two unequal readings $k,k'\ge0$ the difference quotient is exactly $-\int[(b+k)(b+k')]^{-1}d\rho(b)$. Each contribution has the same sign. With a finite inverse first moment and an infinite inverse second moment, the quotient diverges to $-\infty$ as $k,k'\downarrow0$. For a fixed massless pole the difference of $1/K_a$ on the two rays above approaches $a^2(s-3l)/[64(s+3l)]$ as $t\to0$, subleading to the common $1/(8t^2)$ pole.

For general scalar $F$ with $F'$ continuous at zero and $F'(0)\ne0$, the mean value theorem gives the equal-length quartic gap multiplied by $F'(0)$. If $F$ has a second-order Taylor expansion, the additional quartic term from $F''(0)$ is radial because the leading quadratic term is radial. Mere differentiability of $F$ at zero controls the leading term only. For example $F(k)=k+k^2\sin(1/k)$ with $F(0)=0$ has $F'(0)=1$, and its quartic directional difference divided by $t^4$ oscillates on the two P1 rays. The two sine arguments have the same diverging leading term $1/(8t^2)$ and finite offsets differing by $a^2/64$ for these rays. At $a=1$ this difference is nonzero modulo $2\pi$.

As a mass model on the actual nineteen vertices, let $B=\beta I+\tau L_U$, with $\beta>0,\ \tau\ge0$, and $L_U$ the Hermitian graph Laplacian defined by $\sum_{\{i,j\}}|z_i-U_{ij}z_j|^2$ on the 135 published edges, $|U_{ij}|=1$. All phases satisfy $B\ge\beta I$, including actual-zero phases when they enter only through these internal links. For common $\beta,\tau$, the maximum degree 18 also gives $B\le(\beta+36\tau)I$. For a finite nonzero mixture this bounds $-F'(0)$ between $\rho((0,\infty))/(\beta+36\tau)^2$ and $\rho((0,\infty))/\beta^2$. This test uses the full range of phases and requires no approximation to a zero ordinate. In the exact unit-edge example $B=I+L_1$, read the delta source at the pole $p_\star=(17,17,17)$. Since that pole touches the other eighteen sites, $B^{-1}e_\star=(e_\star+\mathbf1)/20$, giving $F(0)=1/10$ and $F'(0)=-11/200$. Taking $B=bI$ instead gives the matched-mass reading with the same spatial result at any multiplicity, including 1 and 19. [Shell definition and edge rule](https://github.com/the-omega-institute/trureturing-books/blob/72dd1727dc652a3034ddb6350174484b0efdd8d5/books/omega-unification/en/ch01-behrend-shell-and-frequencies.md#sec-ou-1-1)

For exact P1 integration the mass is consistent. On a simplex the mass entries are $V(1+\delta_{ij})/(24\cdot30)$ before multiplying by $B$. The same assembly gives diagonal, short off-diagonal, and long off-diagonal mass entries $V(1/3,1/30,1/60)$. Thus the scalar mass symbol divided by $V$ is

$$
m_a(p)=\tfrac13+\tfrac1{15}\sum_i\cos(aA_i)
                    +\tfrac1{30}\sum_{i<j}\cos(a(A_i+A_j))
      =1-\tfrac{a^2}{12}q+a^4\big(q^2/240-R_4/720\big)+O(a^6|p|^6).
$$

The actual inverse covariance for site coordinates is $K_a^{\rm P1} I+m_a B$. In the mass inner product the generalized kinetic symbol is $K_a^{\rm P1}/m_a=q+a^2(q^2-R_4)/12+O(a^4|p|^6)$, with squared-mass shifts $B$. Its anisotropic coefficient is the same as for mass-lumped P1. For site sources coupled directly to vertex values, the anisotropic quartic coefficient multiplying $R_4$ in $j^*(K_a^{\rm P1}I+m_a B)^{-1}j$ is

$$
\frac{a^2}{12}j^*B^{-2}j+\frac{a^4}{720}j^*B^{-1}j.
$$

The first term comes from the kinetic stiffness and the second from the consistent mass. Both signs are positive for nonzero $j$. An interpolated source paired by the consistent mass supplies one factor $m_a$ at each endpoint and reverses the sign of the second term. With fixed $B$ the leading order-$a^2$ gap persists as $a\to0$. For a single mass square $b=60/a^2$ the two terms cancel at fixed cutoff in that particular interpolated-source reading. Such a cutoff-scale source effect leaves the kinetic norm unchanged. These examples specify the source convention needed for claims about a measured dispersion. A momentum-dependent choice of readout or a coupling with mixed internal and spatial derivative terms can go beyond the common-symbol hypothesis.

## Connection to Q4

The metric variation of the canonically coupled action is $\delta S_m=-\frac12\int T^{\mu\nu}\delta g_{\mu\nu}\,dV_g$, with $T^{\mu\nu}=\langle\nabla^\mu\phi,\nabla^\nu\phi\rangle-\frac12g^{\mu\nu}(|\nabla\phi|^2+\langle\phi,B\phi\rangle)$. For covariantly constant $B$ this stress is conserved on the scalar equation of motion. In the simplicial action a source for squared lengths is obtained by differentiating the matter stiffness **and** mass with respect to the local simplex metrics. For a uniform metric variation $h$, the map $U:h\mapsto(e^{\mathsf T}he)_e$ of Appendix H gives the same variation by the chain rule. The action therefore defines the vertex field form and its coupling to the gravitational source. Inferring an inner product on squared-edge perturbations requires a further law. For example, integrating out real scalars on a finite massive lattice gives $\frac12\log\det H_m$ with $H_m$ the matter inverse covariance for a specified site measure. Its second variation has terms $\frac12\operatorname{Tr}(H_m^{-1}\delta^2H_m-H_m^{-1}\delta H_m H_m^{-1}\delta H_m)$. This involves the full propagator and mixed edge entries in general.

Under the explicit prescription $W_{ee}\propto c_e$, P1 gives a singular $W$ outside Appendix H's positive diagonal class, and finite volume gives a positive $W$ with ratio $16:3$. Appendix H's uniqueness test therefore excludes the finite-volume identification from preserving all signed transverse traceless residues under that spectral rotation. If one imposes rotational agreement through fourth order on the nearest-neighbor scalar symbol, then identifies its weights with $W$, the resulting $3:1$ passes exactly that Gaussian stress test. The fourth-order requirement is an additional finite-spacing condition. Its continuum inferences are limited to the specified residue, and the scalar anisotropy computed here vanishes at fixed physical momentum in the continuum limit. Q4 still needs a common microscopic action or measure fixing the gravitational prescription and universal matter coupling, the interacting Lorentzian continuum with the required vertex and positivity, an absolute Newton normalization, and a radiatively stable vacuum energy. The other three unification questions are outside this comparison. [Gaussian residue and curvature scope](https://github.com/the-omega-institute/trureturing-books/blob/72dd1727dc652a3034ddb6350174484b0efdd8d5/books/omega-unification/en/appendix-h-regge-edge-norm.md#ou-regge-tt-edge-norm) · [Refined Q4](https://github.com/the-omega-institute/trureturing-books/blob/72dd1727dc652a3034ddb6350174484b0efdd8d5/books/omega-unification/en/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy)

## Replay

Run from this directory with standard-library Python 3.

    python3 -B ch39-common-scalar-regge-weights.py

The exact checks assemble the stiffness and consistent mass on translated chains, check all 120 Voronoi vertices against the 30 cuts and sum the facet-volume minors, compare second and fourth moment polynomials in four independent variables, evaluate the ray coefficients through sixth order, and solve the nineteen-site mass resolvent over the rationals. The lattice completeness argument, positivity for general internal phase data, and interpretation of the spin-two test are supplied by the written derivation and fixed Appendix H.
