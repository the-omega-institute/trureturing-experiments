# A center-free three-spinor signal on shrinking spherical caps

Take a geodesic cap of radius $r$ on the round unit $S^3\subset\mathbb R^4$ and three independent normalized volume draws $q_i$ from this cap as the reference law. Conditional on the cap, let $P_i=q_iq_i^\top$, $M=EP_i$, $A_i=P_i-M$, $F=\operatorname{tr}(A_1A_2A_3)$ and $L_r=\|F\|_\infty$. For $L_r>0$ and $0<c<1$ the densities $1\pm cF/L_r$ define strictly positive preparations. Integrating over any one draw gives one, so all three two-spinor laws agree exactly, including their full dependence on any recorded common cap parameter. The observed real Bargmann triple is
$$
 B=\operatorname{tr}(P_1P_2P_3)=(q_1\cdot q_2)(q_2\cdot q_3)(q_3\cdot q_1).
$$
Expanding the three factors $P_i=M+A_i$ leaves $F$ plus terms involving at most two draws. Each such term is orthogonal to $F$ under the product reference. Hence the exact difference between the plus and minus expectations is $\Delta B=2c\,E[F^2]/L_r$. The three-by-three Gram determinant $G=1+2B-\sum_{i<j}(q_i\cdot q_j)^2$ has difference $\Delta G=2\Delta B$. Both observables are invariant under separate lift signs and common orthogonal rotations. [Real Bargmann product and Gram closure](https://github.com/the-omega-institute/trureturing-books/blob/97105fef4b7f8807bf1a9495e4a38aafc5692f00/books/omega-math/en/ch06-bargmann-gram-spherical-trigonometry.md)

For a volume cap one has the sharp asymptotics
$$
 E F^2=\frac{198}{4375}r^8+O(r^{10}),\qquad
 L_r=\frac{33}{20}r^4+O(r^6),\qquad
 \Delta B=\frac{48c}{875}r^4+O(cr^6).
$$
If the arc length is specified *exactly*, draw uniform independent tangent directions and take the three endpoints at distance $r$ from the cap center. This surface law gives instead
$$
 E F^2=\frac{2}{9}r^8+O(r^{10}),\qquad L_r=2r^4+O(r^6),\qquad
 \Delta B=\frac{2c}{9}r^4+O(cr^6).
$$
In either law using the unnormalized perturbation $1\pm cF$ multiplies the mean difference by $L_r$ and gives a leading term of degree eight. The fourth power refers to the unscaled observable $B$ under the stated sup-normalized perturbation.

**Readout and the common height.** A single trial must furnish the three edge comparisons for the same triple. For the real comparison share $(1+q_i\cdot q_j)/2$, converting shares to signed dot products and multiplying gives $B$. With conditionally independent comparison bits of those means on that trial, the product of their $\pm1$ encodings has conditional expectation $B$. For $r<\pi/4$, the common cap lifts have positive pairwise dot products, so the square root of the product of the three ideal real squared overlaps also gives $B$. For ideal coordinated shares the scaled reading $G/r^4$ remains bounded: by the exterior-product formula, $G=\|q_1\wedge(q_2-q_1)\wedge(q_3-q_1)\|^2\le16r^4$ for small $r$. Its mean gap tends to $96c/875$ on volume caps and $4c/9$ on fixed-radius shells. Restricting observation to separate pair averages removes this simultaneous information. These comparisons use real quaternionic four-coordinate dots. The complex Hopf-ray overlap projects away a phase and requires a separate readout model. [Real spinor comparison and Hopf-ray kernel](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7310238760)

The cap center need not be recorded. Applying an independent common Haar left rotation to all three spinors leaves $B,G$ invariant, makes the single-spinor marginals Haar, and preserves equality of the pair laws. Given a zero height $H$ select the same radius $r(H)$ for the two preparations, center and normalize within that conditional cap, and average the exact conditional differences. For $r(H)=\epsilon a(H)$ with bounded nonnegative $a$ and $E a^4>0$, the volume-cap gap is $(48c/875)\epsilon^4 E a^4+O(c\epsilon^6 E a^6)$ with the common law of $H$. At zero radius both preparations are the same point mass and their gap is zero. For the shell replace $48/875$ by $2/9$. A single fixed great circle imposes another geometric condition. All projectors are then supported in one fixed real two-plane, and each centered $A_i$ restricts to a traceless symmetric two-by-two matrix. Its two basis matrices square to the identity and anticommute, so every product of three has zero trace. Thus $F=0$ for any draw law on that common great circle.

**Leading tensor.** Place the center at $(1,0,0,0)$ and write $q=(\cos\theta,\sin\theta\,n)$ with $n$ uniform on $S^2$. Set $x=(\theta/r)n$ with $|x|\le1$. On the cap the volume density in $x$ is proportional to $(\sin(r|x|)/(r|x|))^2$, a uniform relative perturbation of $1$ by $O(r^2)$. For the shell $|x|=1$. Let $m=E|x|^2$ under the limiting law, so $m=3/5$ for the volume and $1$ for the surface. Define $k=2m/3$. The off-diagonal block of $A_i$ is $rx_i+O(r^3)$ and the scalar and tangential blocks are $-r^2(|x_i|^2-m)+O(r^4)$ and $r^2(x_ix_i^\top-(m/3)I)+O(r^4)$. An odd number of off-diagonal blocks has zero trace. It follows uniformly that $F=r^4 T+O(r^6)$ with
$$
 T=\sum_{\rm cyclic} x_j^\top [x_ix_i^\top+(k-|x_i|^2)I]x_l ,
$$
where each summand uses the three distinct indices $i,j,l$. The three summands are mutually orthogonal by independent sign symmetry of the $x_i$. Writing $s=|x|^2$, one summand has second moment $(m/3)^2 E[k^2+2(k-s)^2]$ since the bracket has eigenvalues $k,k-s,k-s$. For the volume $E s^2=3/7$, and for the surface $s=1$. These moments give the two eighth-order coefficients above.

**Sharp normalization.** Put $a=x_1\times x_2$, $b=x_2\times x_3$, $d=x_3\times x_1$, $h=(x_1+x_2+x_3)/3$, $D=\sum_i|x_i-h|^2$, $V=a+b+d$. Then
$$
 T=a\cdot b+b\cdot d+d\cdot a+k(3|h|^2-D/2),\qquad 0\le D\le3 .
$$
The cross-product sum equals $|V|^2/3-\tfrac12\sum_{i<j}|h\times(x_i-x_j)|^2$. Indeed the three centered cross products $(x_i-h)\times(x_j-h)$ in cyclic order all equal $V/3$. Also $|V|^2\le3D^2/4$. To see this, choose two orthonormal coordinates on the span of the centered triangle, whose covariance sum has trace $D$. Each of the three squared minors is $|V|^2/9$. Their sum $|V|^2/3$ is the determinant by Cauchy–Binet and is at most $D^2/4$. Degenerate triangles satisfy the same bound by continuity.

Since $|h|^2\le1-D/3$, these facts imply
$$
 T\le D^2/4+3k-3kD/2,\qquad
 T\ge -kD/2+(3k-3D/2)|h|^2 .
$$
The upper quadratic is convex. Its endpoint maximum is $33/20$ for $k=2/5$ and $2$ for $k=2/3$. For $D\le2k$ the lower bound is at least $-kD/2$. For $D\ge2k$ it is at least $3k-(3/2)(1+k)D+D^2/2$, whose minimum is $-201/200$ for the volume and $-9/8$ for the surface. Three coplanar unit vectors spaced by $120^\circ$ attain $T=33/20$ for the volume cap, and three equal unit directions give $T=2$ for the shell. Continuity and full support give the same essential suprema. In particular the fourth powers above give the first nonzero terms for these two observables and these laws.

**Exact radius check.** For any independent isotropic radial law on each draw with the same distribution, take $S=\sin^2\theta$, $v=\operatorname{Var} S$, $g=2E S^2/15$ and $b_0=E[S(1-S)]/3$. The exact reference variance is
$$
 EF^2=2b_0^2(E S^2+2v)+\tfrac{64}{81}v^3+\tfrac53v g^2+\tfrac{35}{12}g^3 .
$$
For verification write $p=S-ES$ and $U=S(nn^\top-I/3)$. The diagonal blocks are $-p$ and $U+pI/3$. The off-diagonal block has covariance $b_0 I$. The scalar, off-diagonal and symmetric traceless blocks have pairwise zero cross covariance, and the covariance of $U$ is $gI$ on the five-dimensional traceless symmetric matrix space under the Frobenius product. Two off-diagonal factors contribute the first term after summing the three possible slots. The all-diagonal trace is $-(8/9)p_1p_2p_3+\sum_{\rm cyclic}(p_i/3)\operatorname{tr}(U_jU_l)+\operatorname{tr}(U_1U_2U_3)$. The displayed summands are orthogonal in $L^2$. For an orthonormal basis $E_a$ of the traceless symmetric space, the squared norm of the last trilinear tensor is $\sum_{a,b}\|\mathrm{proj}_0((E_aE_b+E_bE_a)/2)\|_F^2=35/12$. For each fixed $a$, the squared norms before trace removal sum to $(5/3+1/6)/2$, from $\sum_bE_b^2=5I/3$ and $\sum_bE_bE_aE_b=E_a/6$. Trace removal subtracts $1/3$. This gives $7/12$ for each of the five basis choices. As a check, the whole round $S^3$ has $ES^2=5/8$, $v=1/16$, $b_0=1/24$, $g=1/12$, giving $EF^2=1/192$.

For the fixed-length shell there is also an exact denominator at every $0<r<\pi$. Let $s=\sin^2r$ and $D_i=n_i n_i^\top-I/3$. The trace has the exact decomposition $F=(1-s)s^2 T+s^3\operatorname{tr}(D_1D_2D_3)$ with the surface expression $T$ above. For the second term, choosing signs so that $a=n_1\cdot n_2\ge0$ leaves $D_1,D_2$ unchanged. As a unit-vector quadratic form in $n_3$ its eigenvalues are $(a^2+a)/6-1/9$, $(a^2-a)/6-1/9$ and $2/9-a^2/3$. These follow by diagonalizing in the directions $n_1+n_2$, $n_1-n_2$ and their perpendicular, with endpoints given by continuity. The absolute value is at most $2/9$. Taking all three tangent directions equal realizes simultaneously $T=2$ and $\operatorname{tr}(D_1D_2D_3)=2/9$. Consequently the exact shell response at any such arc length is $2cV_r/L_r$, where
$$
 L_r=2(1-s)s^2+\tfrac29s^3,\qquad
 V_r=\tfrac29(1-s)^2s^4+\tfrac{14}{2025}s^6.
$$

[Exact zero-ordinal average and prime-power readout at three scales](ch39-shell-prime-readout.md)
