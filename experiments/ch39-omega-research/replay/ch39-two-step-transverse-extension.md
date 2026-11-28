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
