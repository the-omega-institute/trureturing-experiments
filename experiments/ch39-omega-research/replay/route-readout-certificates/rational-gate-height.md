# Rational probe height and the sharp approximation order for the 64-gate angular gap

Use a calibrated full projective quaternion endpoint readout. Each of the 64 bilateral gates acts by a real orthogonal matrix $G_j$ on four quaternion coordinates. For a line $Q=[q]$, let $F(Q)=\max_{i<j}|\langle G_i\widehat q,G_j\widehat q\rangle|$, with $\widehat q=q/\|q\|_2$. Let $t_*=(18+\sqrt5)/22$. For each rational quaternion line take a primitive integral representative $q$ (unique up to sign) and set $h(Q)=\sum_{j=0}^3q_j^2$. At budget $H$ put $E(H)=\min_{h(Q)\le H}F(Q)-t_*$. The minimum runs over every primitive projective probe within the budget, including any with coincident gate outputs. For real $H\ge48$ we have

$$\frac{c}{H}\le E(H)\le\frac{24\sqrt{10}}{H},\qquad c=\min\{919822/10^6-t_*,\;1/16000\}>0.$$

Consequently the difference between the optimal real angular gap and the best rational angular gap has order $H^{-1}$, and so does the difference of the corresponding nearest-line decoding thresholds. Constants here refer to primitive squared norm. In terms of Euclidean radius $B=\sqrt H$ the order is $B^{-2}$. For the decoder the allowed angular error is strictly below half the actual gap. [Real optimum and rational integer certificate](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7438354766)

## Uniform lower bound

 Use the closed cubic chamber and write the representative $(1,x,y,z)$ there. The chamber reduction uses inverse, conjugation by proper signed coordinate permutations, and independent cubic left/right multiplications. It can always be composed into $AqB$ or $A\bar q B$ projectively, with $A,B$ cubic quaternions. A cubic quaternion has an integer representative of squared norm $1,2$ or $4$. Norm multiplicativity and primitive reduction show that the resulting integer tuple $(w,p_x,p_y,p_z)$ has $w^2\le16H$, with $w>0$. Denote the unique optimum in this chamber by $(x_*,y_*,0)$ and write $d=\max(|x-x_*|,|y-y_*|,z)$. Here $y_*=(7-\sqrt5)/22$ and $11y_*^2-7y_*+1=0$. The nonzero integer $11p_y^2-7p_yw+w^2$ has absolute value at least one. Since $0\le y,y_*\le\sqrt2-1$ implies $|11(y+y_*)-7|\le7$, factoring the polynomial difference gives $d\ge |p_y/w-y_*|\ge1/(7w^2)\ge1/(112H)$.

The global interval certificate linked above either guarantees $F\ge919822/10^6$ or places the point in the local box $d<1/1000$. In that box one of the three active unnormalized correlation numerators minus $t_*N$, with $N=1+x^2+y^2+z^2$, is at least $d/50-6d^2\ge7d/500$. This uses the verified directional lower bound on each face of the supremum-norm unit half-sphere of feasible perturbations and the absolute coefficient sum of the quadratic remainder. Because $N\le1+3(\sqrt2-1)^2<2$, we have $F-t_*\ge7d/1000\ge1/(16000H)$. Combining the two regions proves the displayed lower bound.

## Constructive upper bound

 The exact relation $x_*+3y_*=1$ reduces simultaneous approximation to one continued fraction. From $1/y_*=(7+\sqrt5)/2$ we get $y_*=[0;4,\overline{1}]$. Its convergents $p/q$ starting with $1/4$ satisfy $|p/q-y_*|<q^{-2}$, $0<p/q\le1/4$, and consecutive denominators increase by a factor at most two. Choose the largest such $q\le\sqrt{H/3}$. It exists when $H\ge48$ and satisfies $q>\sqrt{H/3}/2$. The tuple $u=(q,q-3p,p,0)$ is primitive and has squared norm at most $3q^2\le H$.

In the chart with real coordinate one, normalization of $(1,x,y,z)$ is 1-Lipschitz in Euclidean norm. Along the straight segment every unnormalized vector has length at least one, and the derivative of normalization is an orthogonal projection divided by that length. The Euclidean chart distance of $u$ from the optimum is $\sqrt{10}|p/q-y_*|$. Each overlap on unit vectors has Lipschitz constant at most two because $G_i^\top G_j$ is orthogonal. The same bound holds after taking absolute values and the finite maximum. Therefore $F([u])-t_*\le2\sqrt{10}/q^2<24\sqrt{10}/H$. For the angular result, the absolute derivative of $\arccos$ is bounded above and below by positive constants in a neighborhood of $t_*\in(0,1)$. The proven upper bound puts the optimal values in that neighborhood for all sufficiently large $H$.

The common frame, the specified 64-gate menu, and the full projective readout are part of the model. The budget constrains the primitive input line. This is an arithmetic bound on how well the ideal geometry can be approached at finite height.

## Exact lower accumulation constant for the optimal height budget

With the height, overlap loss, readout and 64-gate menu in the preceding sections, let $E(H)$ be the optimum over primitive squared norm at most $H$. Then

$$\liminf_{H\to\infty} H E(H)=\frac{1}{2\sqrt5}.$$

For the angular-gap loss the corresponding constant is $1/(2\sqrt5\sqrt{1-t_*^2})$, and for the half-angle threshold it is half that. These are lower accumulation constants of the height-budget optimum.

**Rigidity of efficient probes.** Take $H\to\infty$ and minimizers with bounded $HE(H)$. The global certificate in the [real-optimum source](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7438354766) forces them into the local chamber box, and the positive directional margin bounds the distance to $(x_*,y_*,0)$ by $O(1/H)$. Write the chamber tuple in primitive integers $(w,p_x,p_y,p_z)$. The height argument of [the two-sided bound](https://github.com/the-omega-institute/trureturing-requests/issues/1631#issuecomment-7438447378) gives $w\le4\sqrt H$. Thus $p_z=O(H^{-1/2})$ and $p_x+3p_y-w=O(H^{-1/2})$ are integers. Both eventually vanish. Every such subsequence is eventually on the exact projective line $(q,q-3p,p,0)$ after cubic normalization. Here $p/q$ is reduced.

Set $y=p/q$ and $N=2-6y+10y^2$. Then the chamber squared norm is $n=q^2 N$. Its smallest primitive height over all projectively equivalent cubic left/right transforms and inversions is exactly $n/2$. Exactly two coordinates of the triple $q,q-3p,p$ are odd, so $n\equiv2\pmod4$. Cubic quaternions have integer representatives of squared norm a power of two. Multiplication on either side by such a representative, followed by primitive reduction, preserves the odd part of the squared norm. Indeed an odd prime dividing all product coordinates would also divide all original coordinates after multiplication by the integral conjugates, since the multiplying norms are invertible modulo every odd prime. The odd part $n/2$ is therefore a lower bound. To attain it, multiply on the left by $1+e$ for a coordinate imaginary unit $e$ that pairs the two odd coordinates and the two even coordinates in the quaternion sum/difference formulas. The three units give all three pairings of the four coordinate positions. The resulting tuple is even and division by two yields squared norm $n/2$, which has no further common factor by the odd-part argument. This left multiplication preserves the output correlations.

**Two local branches.** Put $P(y)=1-7y+11y^2$ and $U(y)=2-6y+8y^2$. On this line and sufficiently near $y_*$, the complete objective is

$$N F=\max\{U,U-P\}.$$

To verify the finite reduction, use the relative correlations listed in the [real-optimum source](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7438354766). Each candidate numerator after multiplication by $N$ is quadratic in $y$. It is active at $y_*$ if and only if its difference from $U$ is a multiple of the minimal polynomial $P$. Exact coefficient comparison gives just $U$ and $U-P$. All other candidates are strictly smaller at the unique optimum, so remain smaller on a neighborhood by continuity and finiteness. Since $P'(y_*)=-\sqrt5$ and $(U-t_*N)'(y_*)=-1$, the continuous quotient $(U-t_*N)/P$ tends to $1/\sqrt5$. Set $K=q^2P(p/q)\in\mathbb Z\setminus\{0\}$. The lower bound $H\ge n/2$ implies

$$H(F-t_*)\ge\frac12\left(K\frac{U-t_*N}{P}+\max(0,-K)\right).$$

For positive $K$ the lower limiting coefficient per unit $|K|$ is $1/(2\sqrt5)$. For negative $K$ it is $(1-1/\sqrt5)/2$, which is larger. Either sign therefore gives the claimed lower bound on the liminf.

**Attainment along a subsequence of budgets.** Start with $(q,p)=(4,1)$ and iterate $(q,p)\mapsto(4q-11p,q-3p)$. These are the convergents of $[0;4,\overline{1}]$ starting with $1/4$ (the first two pairs are $(4,1),(5,1)$ and the matrix satisfies $A^2=A+I$). Its determinant is $-1$. Direct substitution flips the sign of the integer $K$ each step, starting at $-1$. On the subsequence $K=+1$, use the cubic representative of primitive height $H=n/2$. Then $H(F-t_*)=(U-t_*N)/(2P)\to1/(2\sqrt5)$, while $E(H)\le F-t_*$. This proves equality of the liminf. Differentiating $\arccos$ at $t_*$ gives the angular version.

Run `python3 rational_gate_height.py` to check the active branches and the alternating integer forms. The script uses only standard-library rational arithmetic. [Exact replay](rational_gate_height.py)
