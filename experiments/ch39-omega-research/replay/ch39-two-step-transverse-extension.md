# Completing the ten circle readings to a full fourth-order jet

Consider the [ten center circles](ch39-two-step-directional-curves.md) on the product-one torus. Suppose the raw scalar $b=-B$ and each of the four components of the kinetic vector $Y$ are known along all ten circles. Their frequencies there are integers of absolute value at most six, so thirteen equally spaced samples per circle recover these data by Fourier inversion. Fix the common scale of the raw fields. A local completion consists of real two-step symbols having exactly the given readings, the prescribed light and heavy center values, an invertible common oriented light velocity for $Y_s/b_s$, and equal full Taylor jets of this ratio through degree four. The torus gap and absence of additional overlap zeros can be checked on any resulting global symbol.

## Which terms are invisible?

There are 61 word frequencies $f=u+v$ with $u,v\in\{0,\pm e_1,\ldots,\pm e_5\}$. No two different frequencies in this list differ by a nonzero multiple of the all-ones vector, since their difference has word length at most four. On the circle with direction $w$, all terms with $f\cdot w=n$ contribute to a common frequency. The 130 by 61 zero-one matrix of these sums has rank 55. In center charges $-2,-1,0,1,2$ the ranks are respectively $15,5,15,5,15$. Directions belonging to the same permutation orbit have labeled sites throughout. [Exact restriction matrix and cubic rank](ch39-two-step-transverse-extension.py)

The six missing real coefficients are precisely the divergence-free sine currents on the complete graph of the five coordinates. Each is a linear combination of the six oriented triangles through vertex 1,
$$
 \sin(\theta_1-\theta_i)+\sin(\theta_i-\theta_j)+\sin(\theta_j-\theta_1),
 \qquad 2\le i<j\le5 .
$$
On a two-level direction each triangle either has three zero differences or two opposite differences and one zero. The six functions are independent because each triangle owns its edge $(i,j)$ away from vertex 1. They span the restriction kernel by rank. Their constant and linear terms vanish, and they are odd and invariant under the center shift. Write $\mathcal H$ for their space of homogeneous cubic Taylor terms. The map from currents to these cubics is injective. Each cubic is translation invariant, so its values on the zero-sum space determine its polynomial on all five coordinates. The coefficient of $k_i^2k_j$ with $i,j\ne1$ reads the corresponding edge weight. There is no quartic term.

## Linear extension test at unequal masses

First solve the Fourier restriction system over the reals. If consistent, choose one representative $(b,Y)$ of the data. Through degree four every other extension adds a common $h\in\mathcal H$ to all the scalar expansions and a common $T\in\mathcal H^4$ to the kinetic expansions. Center values, gradients and quadratic terms are already determined. Check the light and heavy signs, all kinetic center zeros, and the common nonsingular oriented velocity $V$ defined by $dY_s=m_s V$, $m_s=b_s(0)>0$, for the three lights. Set $R_s=b_0Y_s-b_sY_0$ for $s=\pm1$ and require the terms through degree two to vanish.

Suppose some outer mass differs from $m_0$. The cubic equation is
$$
 [R_s]_3+(m_0-m_s)T=0.
$$
The differing pair determines $T$. Check its membership in $\mathcal H^4$ and both outer equations. The quartic equation is
$$
 [R_s]_4+(db_0-db_s)T+(m_s-m_0)h\,Vk=0 ,
$$
where the differentials are evaluated at $k$. On a differing pair the map $h\mapsto h\,Vk$ is injective, so this linear system determines at most one $h\in\mathcal H$. Check both outer equations again. These checks are necessary and sufficient for local completion: they are exactly the coefficients of $(b_0+h)(Y_s+T)-(b_s+h)(Y_0+T)$ through order four. Inverting the current-to-cubic isomorphism gives the unique raw symbols. Thus at unequal masses even in the exceptional gradient locus there is at most one completion of the measured circle data, with no remaining transverse parameter search for those data. Existence for some choice of circle data and the full-torus requirements remain open.

If the three masses agree and the normalized velocities match, the quartic coefficient multiplying $h$ vanishes. The light-center equations then leave an invisible scalar perturbation undetermined. With the required heavy-center signs, the [equal-mass two-step obstruction](ch39-three-step-fifth-jet.md) already excludes this case.

## Exactly which ten raw profiles have a common lift?

Prescribe ten real trigonometric polynomials with frequencies in $[-6,6]$, one per labeled direction $w=2\mathbf1-5(e_i+e_j)$. Their values may lie in any real vector space of finite dimension. They are the restrictions of a common two-step symbol if and only if, at each uniform center, the ten values agree and the ten derivatives are evaluations $D_s w$ of one linear map on the zero-sum tangent space. These are requirements on the raw fields, before testing fourth-order matching. Necessity follows by evaluating and differentiating any lift.

For sufficiency first interpolate the five center values using the constant and the real and imaginary parts of $\operatorname{mean}(z)$ and $\operatorname{mean}(z^2)$, with squares taken entry by entry. At the centers these are the five cyclic Fourier modes, and all have zero tangent derivative. Put $Pz=z-\operatorname{mean}(z)\mathbf1$. The real and imaginary parts of $Pz$ and $P(z^2)$ have zero center values, and their derivatives give the two nonconstant Fourier harmonics of the site label times the identity on the tangent space. The neutral vector $\operatorname{Im}(z\,\overline{\operatorname{mean}(z)})$ has tangent derivative equal to the identity at all five centers and zero center values. Taking linear maps of these five vectors therefore realizes arbitrary prescribed $D_s$ by five-point Fourier interpolation.

Subtract this common symbol. The residual on each circle vanishes to second order at five points and hence is $\sin^2(5t/2)(a_w+b_w\cos t+c_w\sin t)$. On that circle,
$$
 Pz=-\tfrac15(e^{-3it}-e^{2it})w.
$$
For real symmetric bilinear forms $H,K,J$ on the tangent space take their complex bilinear extensions. The restrictions of $H(Pz,\overline{Pz})$, $\operatorname{Re}K(Pz,Pz)$ and $\operatorname{Im}J(Pz,Pz)$ are, respectively,
$$
 \tfrac4{25}\sin^2(5t/2)H(w,w),\quad
 -\tfrac4{25}\sin^2(5t/2)\cos(t)K(w,w),\quad
 \tfrac4{25}\sin^2(5t/2)\sin(t)J(w,w).
$$
The ten values $H(w,w)$ specify an arbitrary quadratic form by the [invertible directional evaluation matrix](ch39-two-step-heavy-velocities.py). Choose each form independently in each output component to give the desired residuals. Each expression is a sum of words of length at most two. This constructs a common raw lift. The 55 visible parameters per real component separate into five common values, twenty derivative entries, and thirty residual coefficients. For zero center values the count is fifty. The six invisible currents and the transverse matching equations above still apply.

## Remote zero signs on radial circles

Suppose both heavy velocities are scalar in the common light frame. At unequal light masses the [transverse profile bound](ch39-two-step-heavy-velocities.md) gives at least four circles on which the kinetic vector stays on its tangent line $\mathbb R Vw$ everywhere. Outside the fifteen possible shared gradient shapes that bound gives at least six such circles. On each write $Y(tw)=y(t)Vw$. The three light zeros have positive derivatives $y'=m_s$. Let $p$ of the two heavy scalar derivatives be strictly positive. There are at least $3+p$ upward crossings. Between consecutive upward crossings a periodic scalar has a downward crossing. The trigonometric polynomial has finitely many zeros because its light derivatives are nonzero. At most $2-p$ uniform centers can account for downward crossings. Thus every radial circle contains at least $1+2p$ distinct kinetic zeros away from the five centers, including when a remaining heavy derivative vanishes. These points from different circles are distinct: a noncentral point has two unequal coordinate values, and its unique two-element block identifies the circle. Consequently at least $4(1+2p)$ such points occur, or $6(1+2p)$ outside the fifteen shared patterns. A gapped kernel with exactly the three light overlap zeros needs $b=-B<0$ at every one of these additional kinetic zeros. Satisfying these signs on the circles leaves the gap and possible additional zeros elsewhere on the torus to check.

## Ten gapped circle matches can all miss a transverse obstruction

Use $h=4\pi/5$, $a=\cos h=-(1+\sqrt5)/4$, $d=\cos(2h)=(\sqrt5-1)/4$. Take the same scalar $b(t)=P(\cos t)$ on every circle and the kinetic vector $Y(tw)=y(t)w$. Set
$$
 k=-\frac{3+\sqrt5}{2},\quad Q(x)=1+k(x-a)+10(x-a)^2,\quad
 S(x)=\frac{(x-a)(x-d)Q(x)}{(1-a)(1-d)Q(1)},\qquad y(t)=\sin t\,S(\cos t).
$$
The quadratic is positive everywhere since $k^2<40$. The only kinetic zeros are $0,\pm h,\pm2h,\pi$ modulo $2\pi$. The central derivative is one. At both outer lights the slope is $m=(15\sqrt5-29)/426\in(0,1)$. Also $y''(h)=0$, since $k=3a/(2(1-a^2))-1/(a-d)$.

Choose the real polynomial $P$ of degree at most six by the following seven linear equations for $b$. Evenness gives the remaining parity-related conditions:
$$
 b(0)=1,\quad b(h)=m,\quad b(2h)=-2,\quad b'(h)=b'(2h)=0,
$$
$$
 b''(h)-m b''(0)=\frac{y'''(h)-m y'''(0)}{3},\qquad
 b'''(h)=\frac{y''''(h)}4.
$$
The equations have an invertible coefficient matrix over $\mathbb Q(\sqrt5)$ after cancelling the common sine factors in the odd derivatives. They give $b(\pi)=(510363\sqrt5-1159885)/2573750<0$. For exact evaluation, the derivative of $\sin t\,T(\cos t)$ is $xT-(1-x^2)T'$ at $x=\cos t$, and the derivative of $T(\cos t)$ is $-\sin t\,T'$. [Exact matrix, mass and sign certificate](ch39-two-step-ten-circle-example.py)

These equations give $y(t\pm h)=[b(t\pm h)/b(t)]y(t)+O(t^5)$, by differentiating the product through fourth order. At both heavies and at the extra zero $\pi$ the scalar is negative. Compactness therefore gives a positive gap on every circle and exactly the three desired overlap zeros on each. The scalar has zero first derivative at all five centers, and the kinetic derivatives at each center are common scalar multiples of $w$. The construction above gives one four-dimensional two-step raw symbol realizing all ten profiles together. At the lights its normalized velocity is the identity. Moreover, every raw lift has zero scalar gradient at both outer lights because the directions span the tangent space. The two outer scalar first jets thus coincide while the middle mass is different. The [paired first-jet obstruction](ch39-three-step-fifth-jet.md#coinciding-scalar-first-jets-at-any-pair-of-light-centers) excludes a full four-dimensional fourth-order match for any extension of these data. The example certifies its gap on the ten circles.

## The missed obstruction persists under independent perturbations

The ten-circle example persists for every pair of outer masses in a neighborhood of $(m,m)$ and every pair of relative scalar gradients in a neighborhood of zero in the eight-dimensional gradient space. The middle mass stays one. In particular one may take three distinct light masses and two linearly independent relative gradients. Each resulting family of raw profiles admits a single two-step lift, has three gapped light zeros on each circle, and matches there through degree four. None of these profiles has a full fourth-order transverse completion after shrinking the neighborhood.

To prescribe the lower jets, set the five scalar values on each circle to $1,m_+,m_-,-2,-2$ in order of middle, outer and heavy centers. Prescribe zero scalar slope at the middle and heavy centers, and at the outer centers use the requested covectors evaluated on $w$. The five kinetic values are zero. In $Y(tw)=y(t)w$ prescribe the slopes of $y$ to be $1,m_+,m_-$ at the lights and the two slopes of the original example at the heavies. These are compatible raw data in all four dimensions. There are thirteen real Fourier coefficients per scalar profile. Its five values and five derivatives can be prescribed by linear interpolation. The three free variations are $(1-\cos5t)$ times $1,\cos t,\sin t$, since a residual has five double zeros.

There are now six coefficients free between $y$ and $b$. For each $z=\pm1$ take derivatives two, three and four of $b(t)y(t+zh)-b(t+zh)y(t)$ at $0$. These six equations are polynomial in the unknown Fourier coefficients and the prescribed data. At the exact example their real Jacobian is nonsingular. In the three variations above, ordered first for $y$ and then for $b$, its determinant reduces to 42 modulo 101 and 159 modulo 181, with fifth roots 95 and 59 respectively and the least positive square root of $-1$ in each field. In coordinates $x=\cos t$, $u=\sin t$ the certifying program differentiates with $x\partial_u-u\partial_x$ and evaluates the product derivatives at the three lights. [Exact interpolation and Jacobian replay](ch39-two-step-ten-circle-example.py)

The real implicit function theorem gives nearby profiles for each choice of lower data. There are only ten circles, so a common open parameter neighborhood suffices. The six kinetic roots of the original profile are simple. Nearby profiles keep the prescribed five zeros and a single extra zero near $\pi$, by simplicity, compactness away from the roots and convergence in the first derivative. The strict scalar signs persist, giving a positive gap on every circle. The raw lift criterion applies to these profiles with their prescribed common center values and linear derivative maps.

Finally full transverse completion is closed locally on this parameter family. Use the linear raw lift above as a continuous choice of representatives. The disparity $m_0-m_+$ stays bounded away from zero. The cubic equation uniquely fixes the candidate invisible kinetic cubic $T$ by division by this difference. The quartic map from the invisible scalar cubic $h_0$ to $(m_+-m_0)h_0 Vk$ has a continuous left inverse on its image, since $V$ is the identity here. A converging sequence of completed data would thus have converging invisible corrections, satisfying both pairs of matching equations at the limit. This contradicts the failure of completion at the base example. This argument gives an open parameter neighborhood without a numerical radius. General two-step fourth-order feasibility remains open.

## A full-torus gap from fifteen fixed circles

For compatible ten-circle data for $(b,Y)$, a globally gapped raw extension exists exactly when the five-vector $(b,Y)$ never vanishes on the fifteen circles with at most two distinct coordinate phases. These are the ten measured pair circles and the five singleton circles with one coordinate evolving at rate $-4$ and the others at rate $1$. One may compute the five additional restrictions using any raw extension.

Indeed, all six invisible triangle currents vanish precisely at these two-level points. For three phases the cyclic sum of their three difference sines is, up to sign, four times the product of the three half-difference sines. It vanishes if and only if two of the phases coincide. If there are three distinct phases, a triangle through the first coordinate and two other phase classes therefore has a nonzero current. With at most two distinct phases the product-one constraint gives the listed circles, since each pair of block sizes is coprime. All raw extensions consequently agree there.

Elsewhere the thirty independent invisible coefficients, six for each of the five outputs, can vary the field value in any of its five directions. On an open chart where one particular triangle current is nonzero, solve the five equations of vanishing for the five coefficients of that current. The solutions are a smooth graph over four torus variables and the twenty-five remaining coefficients, of dimension twenty-nine. Its projection to the thirty-dimensional space of coefficients has measure zero, by the regularity of smooth maps from a lower-dimensional space. The charts admit a countable cover. If the fifteen fixed circles are gapped, almost every invisible correction avoids simultaneous zeros everywhere. Compactness gives a positive minimum and makes the set of good corrections open. This parameter choice concerns raw extensions. The full transverse jet equations can fix the same invisible coefficients uniquely.

For the symmetric ten-circle example, one can calculate its determined singleton profile by a permutation-equivariant lift. Put $p=\sum_jz_j$. Express the even scalar using $1,\operatorname{Re}p,\operatorname{Re}\sum_jz_j^2,\operatorname{Re}(p^2),|p|^2$ and the odd kinetic vector using the projected imaginary parts of $z,z^2,zp,z\bar p$. The pair profiles determine coefficients in these bases by exact linear solution. On a singleton circle write the results as $b=B_1(\cos t)$ and $Y=w\sin t\,S_1(\cos t)$. The two polynomials have degrees eight and seven. Over $\mathbb Q(\sqrt5)$ the greatest common divisor of $B_1$ and $(1-x^2)S_1$ is one. All fifteen circles are therefore gapped. The example admits a globally gapped raw extension, and one such extension stays gapped under sufficiently small perturbations of its raw readings, using the continuous lift above with its invisible coefficients held fixed.

The five additional circles also detect unwanted light zeros. On each of the intervals $[259/1000,261/1000]$ and $[354/1000,356/1000]$ the scalar polynomial is positive and the kinetic factor has opposite signs at the endpoints. The intervals avoid the uniform centers. Each gives two opposite angles on each singleton circle. These circles intersect only at the centers, so all raw extensions of the symmetric example have at least twenty additional overlap zeros. The sign certificates expand $(1+t)^8 B_1((a+bt)/(1+t))$ for each interval $[a,b]$ and find positive coefficients throughout. [Exact singleton reconstruction, polynomial gcd and signs](ch39-two-step-ten-circle-example.py)

## Three light zeros on each of the fifteen circles

The twenty extra singleton zeros depend on the chosen profiles. In the pair-circle construction replace $Q$ by
$$
 Q(x)=1+k(x-a)+3(x-a)^2-(x-a)^3
$$
and prescribe $b(2h)=-3$ in the seven scalar equations, keeping $k=-(3+\sqrt5)/2$ and the normalization $y'(0)=1$. The two equal outer masses are now $m=(14+10\sqrt5)/19>1$. The same interpolation enforces a fourth-order match on each of the ten pair circles. The middle mass differs from the equal outer first jets, so transverse fourth-order completion is still excluded.

For a circle of either type write $Y=w\sin t\,S(\cos t)$ and $b=B(\cos t)$. At the middle $B(1)=1$. The outer light value is $B(\ell)=m$, where $\ell=a$ for a pair and $\ell=d$ for a singleton. Both types have $B(-1)<0$. Remove the outer root by setting $F(x)=S(x)/(x-\ell)$. In both cases $F$ is square-free, has no endpoint root and is coprime to $B$. On $(-1,1)$ the root counts of $F$ are respectively one and three. The sums of $\operatorname{sign}B$ over those roots are $-1$ and $-3$. For the counts the signed remainder sequence starts at $(F,F')$, and for the sign sums at $(F,F'B\bmod F)$. The sign variations at the two endpoints use exact arithmetic in $\mathbb Q(\sqrt5)$. Thus every other kinetic zero has the heavy sign, and all fifteen circles have a positive gap and only the three designated light species. The full-torus gap criterion gives a globally gapped raw extension. Any additional light species on such an extension would have to lie away from all fifteen circles. [Exact interpolation and root-sign queries](ch39-two-step-ten-circle-example.py)

## A globally gapped three-species kernel that passes all ten circle matches

For the second example above, take the explicit permutation-equivariant raw lift in the five scalar and four vector basis functions. Its kinetic zeros all lie on the fifteen two-level circles. It therefore has a positive gap on the whole torus, exactly three nondegenerate overlap zeros, and the same positive normalized velocity at all three. It passes the full fourth-order comparisons along each of the ten pair circles, while its mixed four-dimensional jet fails the paired first-jet test.

To locate every kinetic zero put $p=\sum z_j$ and write $Y=P\operatorname{Im}(A z+D z^2)$ componentwise, with $A=a_0+Ep+F\bar p$. Interpolation on the pair circle gives
$$
 (a_0,D,E,F)=\left(\frac{61+11\sqrt5}{38},-\frac{6+7\sqrt5}{19},
 \frac{-1+2\sqrt5}{19},\frac{11-3\sqrt5}{190}\right).
$$
At a kinetic zero the five imaginary parts have a common value $k$. Every coordinate phase $z$ then solves $Dz^4+Az^3-2ikz^2-\bar A z-D=0$. Its four roots counted with multiplicity have product $-1$ and sum $-A/D$.

If four phases are distinct, the repeated one must be $-1$, since the torus product is one. The root sum gives $(D+E)p+F\bar p=-(a_0+D)$. The coefficients imply $p$ is real. The other three unit phases have product one and real sum, so their cubic has real coefficients. They are $1,e^{it},e^{-it}$, hence $\cos t=(p+1)/2$. The exact weights give $(p+1)/2>1$.

For three distinct phases the multiplicity partitions are $(3,1,1)$ and $(2,2,1)$. In the first case let $z=e^{it}$ be the tripled phase and $U$ the sum of the other two. Their product is $z^{-3}$ and the fourth quartic root is $-z^2$. In the second case let $z$ be the product of the two doubled phases and $U$ their sum. The singleton is $z^{-2}$ and the fourth root is $-z$. The root-sum equations in the respective cases are
$$
 (D+E)p+F\bar p=D(2z+z^2)-a_0,\quad U=p-3z,
$$
$$
 (D+2E)p+2F\bar p=D(2z-z^{-2})-2a_0,\quad U=(p-z^{-2})/2 .
$$
Both real-linear equations for $p$ are invertible. With $x=\cos t$ write the resulting $U=u(x)+i\sin(t)v(x)$. At a nonreal $z$ the product constraints $U=z^{-3}\bar U$ and $U=z\bar U$ respectively require
$$
 (1+2x)u+(1+x)(2x-1)v=0,\qquad (1+x)v-u=0 .
$$
The first polynomial has degree three and the second has degree two. Each has exactly one root in $(-1,1)$. At that root $u^2+(1-x^2)v^2-4$ is strictly positive, although a sum of two unit phases must have modulus at most two. At $z=1$ both sums also have modulus greater than two. At $z=-1$ both products are $-1$, requiring the real part of $U$ to vanish, and both give $u(-1)\ne0$. The root counts and signs follow from signed remainder sequences over $\mathbb Q(\sqrt5)$. This exhausts all partitions with at least three distinct phases. [Exact phase classification and light counting](ch39-two-step-ten-circle-example.py)

The same open perturbation argument applies at this second example. Its six by six implicit determinant reduces to 77 modulo 101 and 136 modulo 181. Use the continuous raw lifting construction for small independent changes in the two masses and the eight relative gradient coordinates, keeping the invisible correction of this explicit lift fixed. Near each of its three light zeros the kinetic derivative is invertible, so the prescribed zero remains unique there under small perturbations. Away from these neighborhoods the original overlap operator has no zero on a compact set, and the original raw gap is positive everywhere. Both properties persist. Thus three distinct light masses and two independent relative gradients are possible within an open family of globally gapped three-species examples that pass the ten circle matches and fail full transverse fourth-order completion. Unrestricted full fourth-order feasibility is still open.
