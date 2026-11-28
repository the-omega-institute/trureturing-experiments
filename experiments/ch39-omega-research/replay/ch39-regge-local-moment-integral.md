# A local conditional integral for the first Regge shape moment

Use the squared-edge Lebesgue measure, the $4^4$ periodic Freudenthal lattice and the admissible cone $C$ with simplex fatness at least $1/16$. The shape law on $D=C\cap\{V\le1\}$ is normalized by its Lebesgue volume. Put $T=S_R/\sqrt V$, $a=1920$ and let $F_\sigma=\sum_{h\subset\sigma} A_h(2\pi/n_h-\theta_{\sigma h})$, so that $S_R=\sum_\sigma F_\sigma$. The local hinge valences are four and six. [Geometry and normalization](ch39-regge-shape-support.md)

Give $C$ the probability density $e^{-V}/(\Gamma(a+1)|D|)$ in squared-edge coordinates, and call this law $\rho$. For any measurable set of shapes the volume under the cutoff $V\le v$ is $v^a$ times its volume under $V\le1$. Thus the shape marginal of $\rho$ agrees with the original one, and $V$ under $\rho$ is independently gamma distributed with shape $a$ and unit rate. For $k=1,3$ this gives
$$
 \mathbb E_D[T^k]=\frac{\Gamma(a)}{\Gamma(a+k/2)}\mathbb E_\rho[S_R^k].
$$
Translations and permutations of the four axes act transitively on the 6144 simplices. In particular $\mathbb E_\rho[V_\sigma]=1920/6144=5/16$ at any fixed simplex. To obtain the shape mean, multiply $\mathbb E_\rho[F_\sigma]$ by $6144\,\Gamma(a)/\Gamma(a+1/2)$, between $140.22610372$ and $140.22610373$. Cubing a single simplex contribution would discard the cross correlations in $S_R^3$.

## Ten variables conditional on their neighbors

Let $x$ be the ten edges of a reference simplex. Exactly 106 simplices have at least one edge in $x$. Their union contains another 200 edges $b$. For each of these 106 simplices let $w_\tau$ equal $e^{-V_\tau}$ on its positive-definite, fat admissible domain and zero elsewhere. Conditional on $b$, the mean of $F_\sigma$ is, for almost every boundary configuration,
$$
 \frac{\int F_\sigma(x)\prod_\tau w_\tau(x,b)\,d^{10}x}
 {\int\prod_\tau w_\tau(x,b)\,d^{10}x}.
$$
Indeed, after conditioning on every edge outside $x$, all other simplex factors cancel. The remaining function depends only on $b$, so conditioning just on $b$ gives the same expression. Its outer average uses the joint $b$-marginal of $\rho$.

For a one-edge update inside this integral, keep the other squared edges fixed and write $u$ for the variable edge. Its allowed set is an interval, up to endpoints. In each incident simplex the Gram matrix is affine in $u$, and the intersection of the positive-definite cone with $\det(G)^{1/4}\ge 16^{-1/4}\max_e q_e$ is convex by concavity of the determinant root. Intersect the intervals over incident simplices and require $u>0$. For almost every admissible conditioning point the interval has positive length. On it the conditional density is proportional to $\exp(-\sum_{\tau\ni u}V_\tau(u))$. Take the origin at a vertex outside the variable edge. Only the two symmetric off-diagonal entries for that edge vary. The complementary two-vector Gram block is positive definite, so Schur complementation expresses the determinant as a positive constant times $d_1d_2-(c-u/2)^2$, with $d_1,d_2,c$ fixed. The square root is concave there. The log density is consequently convex on its allowed interval. On any closed interior subinterval the exponential of the midpoint tangent to the log density and the exponential of its endpoint secant give integrable lower and upper bounds on the unnormalized conditional mass.

For example, hold every other squared edge at one. Each incident simplex has $\det G=(8u-3u^2)/16$. Its two-vector complementary Gram block has determinant $3/4$ and its Schur complement has diagonal $2/3$ and off-diagonal $2/3-u/2$. The common allowed interval starts at $(4-\sqrt{13})/3$, where $8u-3u^2=1$, and ends at the unique positive root of $u^3+3u-8=0$, where $8u-3u^2=u^4$. With $n_e$ incident simplices the unnormalized conditional density on that interval is $\exp[-n_e\sqrt{8u-3u^2}/96]$. This gives a one-dimensional test case at either edge incidence $n_e=12,24$.

## Controlled cutoff for integration

Retain the box $B=\{q_e\le160\text{ for every }e\}$. Each edge occurs in at least twelve simplices, and $Q_\tau^2\le96 V_\tau$ for the maximum squared edge $Q_\tau$. Hence $B^c$ implies $V>3200$. In each simplex $A_h\le\sqrt3 Q_\tau/4$ by the triangle area bound for a given largest side. Also $|2\pi/n_h-\theta|\le2\pi/3$. Summing ten faces and applying $\sum_\sigma \sqrt{V_\sigma}\le\sqrt{6144V}$ gives $|T|<7000$.

Replace $\mathbb E_\rho[S_R^k]$ in the first formula by $\mathbb E_\rho[S_R^k\mid B]$, keeping the original gamma prefactor. The absolute error is below $10^{-124}$ at $k=1$ and $10^{-117}$ at $k=3$. To check this, let $G_s$ be unit-rate gamma of shape $s$ and put $p=\Pr(G_a>3200)$, $p_k=\Pr(G_{a+k/2}>3200)$. The discarded absolute integral after gamma normalization is at most $7000^k p_k$ by integration against $V^{k/2}$. The normalized error after conditioning is bounded by $7000^k(p_k+p)/(1-p)$. The moment generating function at $2/5$ bounds each tail by $e^{-1280}(5/3)^{a+k/2}<10^{-129}$. The box therefore controls truncation of the physical average. The sign of the remaining integral, including the exterior marginal for the mean, is open. [Exact periodic incidences and interval bounds](ch39-regge-local-moment-integral.py)

## Midpoint tests for the cutoff and its shape density

The admissible cone is convex. On positive definite Gram matrices the map $G\mapsto(\det G)^{1/4}$ is concave, the Gram matrix is affine in the squared lengths, and the longest squared edge $Q_\sigma$ is convex. Thus the local constraint $(\det G_\sigma)^{1/4}\ge Q_\sigma/2$ is preserved under interpolation. The physical cutoff $D$ has positive-volume sets whose entire midpoint set lies outside $D$.

Give all edges squared length one except the 256 forward body diagonals. Write $4/3+u_x=t_x$ for the squared length of the diagonal based at $x$. The 24 simplices based at $x$ each contain exactly this body diagonal. Using its starting vertex as the Gram origin and its far endpoint last, the upper left block is $B=(I+\mathbf1\mathbf1^\top)/2$ of order three, and the last column above the diagonal is $t_x\mathbf1/2$. Its Schur complement gives
$$
 d(t)=\frac{t}{2}-\frac{3t^2}{16}=\frac13-\frac{3}{16}(t-4/3)^2,
 \qquad V(q(u))=\sum_x\sqrt{d(4/3+u_x)} .
$$
For $|u_x|\le 1/6$ every Gram matrix is positive definite, and $16d\ge21/4>(3/2)^4\ge Q_\sigma^4$. With all $u_x=-1/6$ or all $u_x=1/6$, multiply every squared length by $7/85$. At either endpoint the squared total volume is $51631104/52200625<1$. At their midpoint it is $157351936/156601875>1$. Continuity gives open balls about the endpoints of equal, positive radius whose midpoint ball misses $D$. Hence normalized Lebesgue measure on $D$ fails the log-concave midpoint inequality.

For any linear functional $\ell$ strictly positive on the nonzero cone, write $q=rz$ with $\ell(z)=1$. The coarea factor is $r^{3839}/\|\nabla\ell\|$, and $r\le V(z)^{-1/2}$. The shape density with respect to Euclidean surface measure is therefore proportional to $f(z)=V(z)^{-1920}$. On **every** such section a superlevel set of $f$ is nonconvex. In the body-diagonal directions impose the single linear constraint $\ell(q(u)-q(0))=0$, leaving at least 255 dimensions. Choose a vertex of the resulting section of the cube $[-1/6,1/6]^{256}$. At most one coordinate can be strictly between the two bounds, since two free coordinates allow a nonzero perturbation in the kernel in both directions. Put $z_\pm=q(\pm u)/\ell(q(0))$ and $z_0=(z_++z_-)/2$. At least 255 terms in $V(q(\pm u))$ are $\sqrt{21/64}$, and any remaining term is at most $\sqrt{1/3}$. The endpoint densities are equal and
$$
 \frac{f(z_0)}{f(z_\pm)}
 \le \left(\frac{1+255\sqrt{63/64}}{256}\right)^{1920}
 <2.89\times10^{-7}.
$$
A level strictly between the midpoint and endpoint densities witnesses the failure of quasiconcavity. The strict inequalities persist on relative neighborhoods in the section. Consequently one cannot infer a signed low curvature moment from convex superlevel sets of this shape density. [Exact incidence, Gram and rational comparisons](ch39-regge-shape-sections.py)
