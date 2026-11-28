# Matching the complete fifth-order jet of three overlap cones in three steps

On the four-dimensional free torus $\prod_{j=1}^5 z_j=1$, $|z_j|=1$, let $\zeta=e^{2\pi i/5}$, $c=\cos(2\pi/5)$. The light centers have all $z_j=\zeta^s$ for $s=0,\pm1$ and the heavy centers have $s=\pm2$. Residual coordinates satisfy $\sum_j k_j=0$, with $z_j=\zeta^s e^{ik_j}$. One word step is one of the five translations or its inverse. A three-step real scalar and center-shift-invariant Clifford vector match all matrix coefficients through degree five, with a uniform free gap. In the subclass with invariant vector and a nondegenerate cone, three steps are minimal at degrees four and five.

## Scalar and vector before polar normalization

Put $M=\sum_j z_j/5$, $N=\sum_j z_j^2/5$, $t=2(1+c)$ and $f=-(t+6c)/(6t+28c)$. Take
$$
\begin{aligned}
 F={}&t-1+\Re\!\left(2tfM-t(1+f)M|M|^2-tfN\overline M-5fM^2+fN+(1+4f)M^3\right),\\
 B={}&-1+F+32(1-|M|^2),\qquad Y_j=\Im(z_j\overline M).
\end{aligned}
$$
Every scalar term takes at most three steps, and the components of $Y$ sum to zero. The vector is the very same function of $k$ around all centers, with linearization $k$. The values of $F$ at $s=0,1,2$ are respectively $0,0,5(1+\sqrt5)/4$ and inversion gives the remaining center values.

To check the Taylor coefficients in all directions, use permutation and inversion averages of the real Fourier characters. Frequencies $v\in\mathbb Z^5$ are equivalent modulo the all-ones vector. Subtracting the median coordinate minimizes their word norm $\sum|v_i|$. At a given center and along a direction $d$, the degree-$j$ moment for an orbit is the permutation average of $(v\cdot d)^j$ times $\cos(2\pi s\sum v_i/5)$ for even $j$ or $\sin(2\pi s\sum v_i/5)$ for odd $j$, up to a common nonzero factor at that degree. On the zero-sum hyperplane the symmetric polynomials in degrees two and three are spanned by $p_2,p_3$, where $p_j=\sum k_i^j$. Degree four is spanned by $p_4,p_2^2$. Evaluate on $(1,-1,0,0,0)$, $(1,1,-2,0,0)$ and $(1,1,-1,-1,0)$: $p_3$ is nonzero on the second and the first and third distinguish the quartic basis. Degree one vanishes by symmetry. The replay checks exact light-center equality in degrees $0,2,3,4$ over $\mathbb Q(\sqrt5)$, factoring out the common $\sin(2\pi/5)$ from odd rows. Inversion gives equality also at $s=-1$. Since $B<0$ at each light center, $Y/(-B)$ has the same coefficients through degree five: the first scalar discrepancy is $O(|k|^5)$ and $Y=O(|k|)$. The matrix obtained by polar normalization is analytic in this ratio there. [Exact orbit moments](ch39-three-step-fifth-jet.py)

## A gap on the entire torus

The sum of the absolute coefficients of the seven terms of $F$ is below seven. If $|M|\le4/5$ then $B>-1-7+32(1-16/25)>1$. If $|M|>4/5$, each phase lies within $\pi/2$ of $\arg M$ because its projection plus the other four unit projections must exceed four. If also $\|Y\|_2<1/200$, every such angular displacement $\delta_j$ satisfies $|\sin\delta_j|<1/160$, hence $|\delta_j|<1/100$. Subtract their mean to obtain $k_j$ with $\sum k_j=0$, $\max|k_j|<1/50$; the torus constraint makes their common remaining phase an aligned center. Every word of length at most three changes there by at most $3\max|k_j|$. Also $1-|M|^2\le\sum_j|e^{ik_j}-1|^2/5\le\max|k_j|^2$. These estimates bound the change of $B$ from its center value by $21/50+32/2500<1/2$. Its absolute center value is at least one. Altogether
$$
 \sqrt{B^2+\|Y\|_2^2}\ge1/200.
$$
To obtain linear normalization $k/m$ with $m>0$, use $Y/m$ and the bound $\min(1/2,1/(200m))$. A positive common rescaling of the vector and scalar preserves the normalized operator and can reach any prescribed bounded reference-gap threshold. A zero of the light operator requires $Y=0, B<0$. In the low-$|M|$ region $B>1$; in the high region $Y=0$ forces all five phases to coincide. The three indicated light centers thus exhaust all light zeros and have the same orientation. The two indicated heavy values have $Y=0,B>0$.

## The two-step obstruction and the boundary of the power construction

Suppose the Clifford vector is invariant under $z_j\mapsto\zeta z_j$ and has an invertible linearization at a light center. Near each light center the complete normalized matrix and $Y/(-B)$ determine each other analytically, since its normalized scalar component is nonzero. If the vector-ratio jets match to degree four, the scalar jets match to degree three: a first nonzero difference of the scalar reciprocals at degree $d\le3$ times the common linear vector produces a nonzero term of degree $d+1$. Permuting coordinates and inverting all phases preserves these linear scalar constraints, common negative light values and positive heavy values. Averaging therefore reduces the scalar test to real character orbits under permutations and inversion.

At radius two there are five such orbits. In the order-independent orbit basis the light-center difference rows of degrees zero, two and three span a space of rank three. Adding the difference of the heavy and light center values leaves that rank at three. This forces their averaged difference to vanish, contradicting the required signs. With radius three, the light differences through degree five have rank seven in the nine-dimensional orbit basis. The replay includes the two fifth-order directions $(1,1,1,1,-4)$ and $(2,1,0,0,-3)$. Adjoining the heavy contrast leaves the rank at seven. Thus a three-step scalar with equal fifth-order light jets cannot give opposite heavy signs. For invariant kinetics, sixth-order matrix matching consequently requires at least four steps. Four steps suffice by squaring the two-step selector vanishing through degree two at each light center and adding the invariant gap term as in the [finite-order construction](Ω复算说明.md#三个轻锥配平到任意指定有限阶需要多远的作用). The minimum in this subclass is therefore four at degree six.

The full space of radius-three averaged scalars has dimension nine. Its absolute moment rows at the light centers through degree four have rank nine. Consequently a three-step scalar vanishing to order five at all three light centers cannot retain strictly positive heavy values, even before averaging. This rules out obtaining the range bound $3\lceil K/5\rceil$ by raising such a flat scalar to powers. It leaves other high-order constructions open. For general two-step kernels the vector can change between centers, so their fourth-order feasibility also remains open. [Exact rank checks](ch39-three-step-fifth-jet.py)

## How exceptional would an unrestricted two-step solution be?

Even without averaging, a two-step scalar with equal third-order expansions at the three light centers is invariant under the center shift on the entire torus. Its 61 distinct frequencies have integer representatives $v$ with $\|v\|_1\le2$ (representatives differing by a nonzero multiple of the all-ones vector are at distance at least five). The 21 with $q=\sum_j v_j=0$ are invariant. Write $x=ik$ and $E_v=\exp(\sum_{j=1}^4(v_j-v_5)x_j)$, truncated to degree four. In the Taylor differences between $s=\pm1$ and zero, a frequency contributes $(\zeta^{sq}-1)E_v$. The rows of degrees zero through three have rank 40 modulo 31 at $\zeta=2$. This certifies a nonzero minor over the cyclotomic field, and the 21 invariant columns vanish identically. Equal scalar jets thus remove every charged mode.

For an arbitrary kinetic vector $C$, let $R$ be its central fourth-order Taylor polynomial in four independent output coordinates. A fourth-order match of normalized matrices requires $C_s-C_0=a_s R$ through degree four for $s=\pm1$, with $a_s$ the degree-three jet of $B_s/B_0-1$. Allowing these two amplitudes to vary freely gives a necessary linear system once $R$ is specified. Each of the four nonzero charges contributes coefficients summing to zero because $C$ vanishes at all five centers. For a charge $q$, choose any one frequency $v_q$ of that charge. Its independent difference columns are $(\zeta^{sq}-1)(E_v-E_{v_q})$ in each output component. This gives $4(40-4)=144$ columns. The amplitude columns are $-x^\beta R$ for $|\beta|\le3$ in each of two center blocks, another 70 columns. Reading the 69 positive-degree terms through order four in four outputs and two blocks gives 552 rows.

For $R$ from $Y_j=\Im(z_j\overline M)$ the rank is 214, modulo both 31 and 101. The replay uses $10iY$ to clear denominators, which rescales all amplitude columns by a single nonzero constant. Consequently there is a full-column-rank minor over characteristic zero, polynomial in the coefficients of $R$. Where it is nonzero, the only solution has zero charged vector coefficients. The vector is then invariant and the scalar sign obstruction applies. Any unrestricted solution must therefore lie in the proper algebraic set where every full-column-rank minor vanishes. This excludes a neighborhood of the displayed kinetic jet. Feasibility within the rank-deficient set remains open. [Two modular rank certificates](ch39-two-step-central-jets.py)

There is a second necessary condition directly on the scalar. Its values or its gradients must differ between some two light centers. To see this, write $b=-B$, and choose linear output coordinates so the linear term of the common ratio $C/b$ is $x$. Let $T_d$ map the 40 charged Fourier coefficients to the two Taylor differences through degree $d$. If $T_1 b=0$, cubic matching gives $T_3 C_j=[x_j T_3 b]_{\le3}$, since the scalar difference starts in degree two. These four identities and $T_1 b=0$ form a linear system in 200 unknowns. Its rank is at least 190 by modular elimination, and $T_2$ has rank 30 (the number of its rows). The full ten-dimensional kernel is therefore the subspace with all charged vector coefficients zero and $b\in\ker T_2$. For a fourth-order match the resulting invariant vector forces equality of the scalar third-order jets, and consequently equal signs at all five centers. Thus even arbitrary kinetic vectors cannot repair a two-step kernel with equal light-center scalar values and gradients. [Exact elimination](ch39-two-step-central-jets.py)

## Equal light-center Wilson masses force a fourth-order obstruction

Suppose that the three light values of $b=-B$ are equal. Fourth-order matching then fails for every two-step vector, including arbitrary anisotropic vectors and arbitrary scalar gradients. To prove this, identify the four-dimensional output with the tangent hyperplane $V=\{x\in\mathbb R^5:\sum x_j=0\}$ using the common invertible linear term of $C_s/b_s$. Write its common quotient jet as $x+F_2(x)+\cdots$. For any center-dependent scalar or vector field $G$ put
$$
 E(G)=(G_++G_-)/2-G_0,\qquad O(G)=(G_+-G_-)/2 .
$$
Let $a=E(b)_1$, $h=O(b)_1$ be linear forms. The degree-two vector contrasts are $E(C)_2=a x$ and $O(C)_2=h x$. At degree three, $E(C)_3\equiv aF_2$ and $O(C)_3\equiv hF_2$ modulo scalar polynomial multiples of $x$. Therefore $a O(C)_3-h E(C)_3\equiv0$.

Write $P$ for the zero-sum projection, $q=P(x_j^2)$, $u=P(x_j^3)$ and $L=\sum x_j^2/5$. For the two charged word families write
$$
 U_n=\sum_j u_j x_j^n,\qquad V_n=\sum_{i\le j}v_{ij}(x_i+x_j)^n .
$$
Here the complex vector coefficients represent the real part of the corresponding Fourier sum. Each family has coefficient sum zero because $C$ vanishes at all five uniform centers. Write $d_j=\cos(2\pi j/5)-1$ and $s_j=\sin(2\pi j/5)$. The Taylor contrasts are
$$
 E(C)_n=\Re\big[i^n(d_1U_n+d_2V_n)\big]/n!,\qquad
 O(C)_n=\Re\big[i^{n+1}(s_1U_n+s_2V_n)\big]/n!.
$$
In particular $d_1\Re U_2+d_2\Re V_2=-2a x$ and $s_1\Im U_2+s_2\Im V_2=2h x$. Polarize quadratic moments as symmetric bilinear forms. Expanding each word gives $U_3=U_1(u)$, $U_2(x,q)=U_1(u)-L U_1(x)$ and
$$
 V_3=3V_2(x,q)-2V_1(u)+6L V_1(x).
$$
Substituting the quadratic constraints into $E(C)_3,O(C)_3$ and using $(a x)(x,q)=(a(x)q+a(q)x)/2$ leaves
$$
 E(C)_3\equiv A u+L D x+\frac{d_2}{2s_2}h q,\qquad
 O(C)_3\equiv A' u+L D' x-\frac{s_2}{2d_2}a q
$$
for real linear maps $A,D,A',D'$ on $V$. Hence
$$
 H q\in W\quad\text{modulo multiples of }x,\qquad
 H=-\frac{s_2}{2d_2}a^2-\frac{d_2}{2s_2}h^2 ,
$$
where $W$ is spanned by $\ell(x) A u$ and $\ell(x)L D x$ with all linear forms $\ell$ and maps $A,D$.

The only quadratic forms $H$ satisfying this inclusion are the multiples of $L$. Wedge with $x$ and use the first four coordinates on $V$. The first family spans a space of dimension at most $64-4=60$ after wedging, since the four independent expressions $x u_j$ map to zero. Here independence refers to the four coefficient arrays giving $x u_j$. The second family is $L$ times arbitrary quadratic vectors. Its projected dimension is at most $40-4=36$ since the four linear multiples of $x$ vanish after wedging. Thus $\dim(x\wedge W)\le96$. Adding the ten columns for $x\wedge Hq$ increases the dimension by at most nine because $Lq$ already belongs to the second family. Evaluating on $\{-1,0,1,2\}^4$ gives ranks 96 and 105 modulo both 31 and 101. A nonzero minor lifts to characteristic zero and attains both upper bounds, so the kernel on quadratic forms is exactly the line spanned by $L$. [Exact projected ranks](ch39-two-step-central-jets.py)

Here $s_2>0$ and $d_2<0$. The two positive multiples of squares in $H$ give it rank at most two, whereas $L$ has rank four. Thus $H=0$ and both $a$ and $h$ vanish. The three scalar first jets now coincide, a case excluded by the rank-190 calculation above. Any fourth-order solution with unrestricted two-step kinetic vector must therefore have unequal Wilson masses at some pair of light centers. The three-step fifth-order construction has equal light masses, so three steps are minimal for fourth- and fifth-order matching under this equal-mass condition alone.

## At most twelve candidates on each line of fixed center masses

Fix an arbitrary real two-step scalar $b=-B$ with three positive light-center values $m_s=b_s(0)$ and two negative heavy-center values. No relation among the three positive values is required. For
$$
 g=\sin\theta_1+\cos\theta_1-\sin\theta_2-\cos\theta_2
$$
all five center values of $b+t g$ are independent of real $t$. On this entire line, at most twelve values of $t$ allow a two-step nondegenerate kinetic vector with fourth-order matching. The bound allows the kinetic vector to be chosen anew at each $t$.

A real two-step kinetic component $f$ has 61 coefficients. Let $V_m$ consist of those $f$ that vanish at the five centers and obey $m_0 Df_s=m_s Df_0$ at $s=\pm1$. The five value rows and twelve independent light-gradient rows have joint rank 17 in the unrestricted coefficient space by a finite-field minor. Hence the five value rows and eight gradient-ratio conditions have rank 13 for each choice of positive $m_s$, giving $\dim V_m=48$.

For any scalar $a$ define the linear map
$$
 K_a f=\left(J^4(a_0 f_s-a_s f_0)\right)_{s=-1,1},
$$
where $J^4$ truncates at degree four in the common local coordinates. On the 56-dimensional subspace of five-center-zero components, $\ker K_g$ is spanned by $g$. Indeed, the five value rows and the coefficient rows of $K_g$ together have rank 60 modulo 101 and 181, while $g$ lies in their kernel in characteristic zero. The Fourier replay specializes both a primitive fifth root and $i$ to each finite field. The gradient of $g$ at center $s$ is $(\cos(2\pi s/5)-\sin(2\pi s/5))(e_1-e_2)$. This factor is positive at zero and negative at $+1$. Since $m_0,m_1>0$, $g\notin V_m$, so $K_g$ restricted to $V_m$ is injective. [Exact directional rank and center interpolation](ch39-two-step-central-jets.py)

Choose 48 rows detecting this injection in a basis of $V_m$. The determinant of the same rows for $K_b+t K_g$ is a degree-48 polynomial with nonzero leading coefficient. Fourth-order matching with invertible velocity requires four independent kinetic components in its kernel. At each feasible $t_0$ the square submatrix thus has nullity at least four. A constant change of column basis makes four columns vanish at $t_0$ and proves that the determinant is divisible by $(t-t_0)^4$. There can be at most twelve distinct such parameters. In every affine space with the five masses prescribed, the candidate set is therefore contained in a proper algebraic subset of measure zero. Determinant roots still require four independent slopes and the gap and sign conditions on the full torus.

## Four independent scalar perturbations meet only finitely many candidates

The four coefficients in
$$
 g_v=\sum_{j=1}^5 v_j(\sin\theta_j+\cos\theta_j),\qquad \sum_j v_j=0 ,
$$
preserve all five center masses. For any base scalar with the prescribed signs, even allowing complex perturbation coefficients, the plane $b+g_v$ contains only finitely many scalar candidates for a fourth-order match. In particular, on each fixed-mass space the complex algebraic set containing all physically feasible scalars has codimension at least four.

Keep the 48-dimensional space $V_m$ of center-zero components with velocities in the prescribed ratios. For $v\ne0$, the linear term of $(g_v)_s$ in real residual momentum is $\beta_s(v\cdot k)$, with $\beta_s=\cos(2\pi s/5)-\sin(2\pi s/5)$. The linear form $v\cdot k$ is nonzero on the tangent space, also for complex $v$. The quadratic equation from $K_{g_v} f=0$ at $s=1$, together with $m_0 Df_1=m_1 Df_0$ and $\beta_1/\beta_0<0$, gives $Df_0=0$. All three light velocities vanish. The cubic equations then give $\beta_0 (f_s)_2=\beta_s(f_0)_2$ for $s=\pm1$. These conditions leave a space $W$ of dimension 24 independent of $v$ and of the masses. The five value rows, twelve slope rows and twenty quadratic contrast rows have rank 37.

In a basis of $W$ the quartic equations form a $70\times24$ matrix $A(v)$ linear in four independent coordinates of $v$. For each of its rows, take the four multiples by the coordinates of $v$. Their coefficient rows span all row vectors of homogeneous quadratics with 24 components: the $280\times240$ matrix has rank 240 modulo both 101 and 181. The pivot minor defining the basis of $W$ is invertible at the chosen prime, so it lifts to a basis over the cyclotomic field where the quartic coefficient minor is still nonzero. If $A(v)y=0$ for $v\ne0$, evaluating the span identities gives $v_j^2 y_i=0$ for all $i,j$, hence $y=0$. This proves $K_{g_v}|_{V_m}$ injective for every complex $v\ne0$. [Matrix of quadratic coefficients](ch39-two-step-central-jets.py)

The homogenized rank conditions on $t K_b+K_{g_v}$ restricted to $V_m$ therefore have no projective solution on $t=0$. Every positive-dimensional projective variety intersects a hyperplane, so the projective rank-drop locus is finite. Nondegenerate matching requires at least four independent elements in the kernel there. For each fixed mass profile the five center values leave an affine space of dimension 56. Linear projection along the four chosen scalar directions has finite fibers on the rank-drop set and target dimension 52. This proves the stated codimension bound and leaves existence on the finite fibers open.

## Coinciding scalar first jets at any pair of light centers

Suppose two light centers have the same value and gradient of the Wilson scalar. A two-step kinetic vector with invertible light velocity can match all three overlap jets through order four only if the third light mass equals the paired mass. For a two-step Wilson scalar as well, the equal-mass obstruction above then excludes the entire case.

Shift the center phases so the pair is at $+t,-t$ and the third is at $r$. This is a fifth-root shift since doubling permutes the five residues. Work on $\sum_i x_i=0$ in real residual momentum, write $a=-B$, and project onto this hyperplane with $P$. The vector and scalar components of the normalized kernel determine $Y/a$ at each light by division, since the scalar component there is $-1$. Apply the inverse common velocity to the output, so $Y_s=a_s F$ through degree four with $F_1=x$. Write $L=\sum_i x_i^2$, $S_3=\sum_i x_i^3$ and $p_d=P(x_i^d)_i$.

The degree-two part $H$ of $a_t-a_{-t}$ gives $Y_{t,3}-Y_{-t,3}=Hx$. Every component of this difference belongs to the span $V$ of $x_i^3,(x_i+x_j)^3$ with $i<j$ for the pair terms. Neutral modes cancel and all charged two-step frequencies are single, doubled, or paired coordinates up to sign. In the twenty cubic monomials after eliminating $x_5$, the fifteen generators have rank 14. Four diagonal copies augmented by the ten columns $(x_j m)_{j=1}^4$ for quadratic monomials $m$ have rank at least 65 by modular minors. For the upper bound on the first rank use $\sum_{i<j}(x_i+x_j)^3=\sum_i x_i^3$. Also
$$
\sum_{k\ne j}(x_j+x_k)^3=-3x_j^3+3Lx_j+S_3 .
$$
Thus $Lx_j\in V$ for every $j$, while the augmented rank forces at least nine independent constraints on $H$. Hence $H=hL$. [Modular minors](ch39-two-step-central-jets.py)

Average the kinetic vector over simultaneous coordinate permutations of input and output. The average of $F_2$ is $\lambda p_2$ for a real $\lambda$: its $i$th entry is a quadratic symmetric in the four other coordinates, hence a linear combination of $x_i^2$ and $L$, and the entries sum to zero. The paired differences of the averaged kinetic terms of degrees one and two vanish. The cubic difference is $hLx$. The quartic difference is $h\lambda Lp_2$ modulo polynomial multiples of $x$, since before averaging it is $hLF_2+(a_t-a_{-t})_3x$. At degree two the difference between the third center and the mean of the pair averages to $\lambda[a_r(0)-a_t(0)]p_2$: the other term is a linear scalar times $x$, and an invariant linear scalar vanishes.

Write $z_i=e^{i(s+x_i)}$. The charged terms of the averaged vector are the real and imaginary parts of the three fields $Pz$, $Pz^{\circ2}$ and $E=P(z_i\sum_{j\ne i}z_j)_i$. Indeed the stabilizer of a distinguished output coordinate distinguishes membership in the frequency support, and projection removes the part shared by all coordinates. Denote the real multiplying coefficients of these real and imaginary parts by $C_j,D_j$ for $j=1,2,E$. The following table gives the residual degree-$d$ coefficients after removing $i^d/d!$ and the center phase $e^{is}$ for the first column, $e^{2is}$ for the other two.

| $d$ | $Pz$ | $Pz^{\circ2}$ | $E$ |
|---|---|---|---|
| 1 | $x$ | $2x$ | $3x$ |
| 2 | $p_2$ | $4p_2$ | $p_2$ |
| 3 | $p_3$ | $8p_3$ | $-3p_3+3Lx$ |
| 4 | $p_4$ | $16p_4$ | $-11p_4+6Lp_2+4S_3x$ |

In the paired cubic difference $p_3$ and $Lx$ are independent, as the zero coordinate at $(1,2,-3,0,0)$ distinguishes them. Modulo multiples of $x$, the quartic forms $p_4,Lp_2$ are independent by their first components at $(0,1,-1,0,0)$ and $(0,1,-1,1,-1)$. Comparing degrees one and three and then two and four in the table therefore gives
$$
 C_2=C_E,\quad C_1=-10\cos(t) C_E,\quad h=\sin(2t)C_E,
 \qquad D_2=D_E,\quad D_1=-10\cos(t)D_E,\quad D_E=2\lambda C_E.
$$
Now set $Z=C_E+iD_E$ and $\xi=1+e^{-2ir}-2\cos(t)e^{-ir}$. Subtracting the mean of the pair from the third center in the first two rows gives
$$
 a_r(0)-a_t(0)=5\Im(Z\xi),\qquad
 \lambda[a_r(0)-a_t(0)]=-\tfrac52\Re(Z\xi).
$$
Substitution yields $C_E(1+4\lambda^2)\Re\xi=0$. The distinct fifth-root phases satisfy $\Re\xi=2\cos r(\cos r-\cos t)\ne0$. Consequently $C_E=D_E=0$ and $a_r(0)=a_t(0)$. For unequal light masses a repeated mass therefore requires different gradients at the two centers where it occurs. Existence with such distinct gradients or with three different masses remains open.

## Common logarithmic gradients at three positive light masses

For a general real two-step kinetic vector with invertible light velocity, unequal positive light masses cannot satisfy full fourth-order matching when the scalar logarithmic gradients agree at all three lights. Here the Wilson scalar itself can be arbitrary analytic. The statement includes a shared nonzero gradient.

Let $a_s=b_s(0)>0$ for $b=-B$, $s=0,+1,-1$, and put $z_s=e^{2\pi i s/5}$. Use complex formal coordinates $x=ik$ and multiply the inverse common velocity on the output by $i$, so the common ratio jet has linear term $x$. Divide the resulting kinetic vectors and Wilson amplitudes by $a_s$ to obtain $G_s$ and $\rho_s$. Then $G_s=\rho_s F$ through degree four, $\rho_s(0)=1$ and the logarithmic-gradient hypothesis makes $\rho_{s,1}$ common. Write $\Delta_s f=f_s-f_0$, $Q_s=\Delta_s\rho_2$, and $L=\sum_j x_j^2/5$. Thus $G_{s,2}$ is common, $\Delta_s G_3=x Q_s$ and $\Delta_s G_4=Q_s F_2+x\Delta_s\rho_3$.

First, each $Q_s$ is a multiple of $L$. Apply alternating sums over permutations of a triple of input coordinates to each component of $x Q_s$. This kills charged modes: every singleton or unordered pair has a stabilizing transposition within the triple. Only neutral frequencies survive, so the pair of cubic contrasts lies along $u=(\Delta_s(1/a))_{s=\pm1}$. Next apply $(1+(ik)(jl))(1-(ij))(1-(kl))$ on disjoint pairs of coordinates. The surviving modes are products of differences $(e^{\sigma x_i}-e^{\sigma x_j})(e^{\tau x_k}-e^{\tau x_l})$, symmetrized under exchange of the pairs. In a neutral product the exchange reverses both signs in its arguments, so its cubic vanishes. The same-sign products have the same leading quadratic, with cubic equal to that quadratic times $\pm(x_i+x_j+x_k+x_l)/2$. Write the unique interpolation $a_s=c_0+c_+z_s^2+c_- z_s^{-2}$. Constancy of the projected normalized quadratic coefficient fixes both unnormalized charged coefficients in proportion to $c_+,c_-$, by independence of the three interpolation columns. Thus the pair of cubic contrasts lies along $v=(\Delta_s[(c_+z^2-c_-z^{-2})/a])_{s=\pm1}$. In the basis $1,z^2,z^{-2}$, independence of $a,1,c_+z^2-c_-z^{-2}$ follows from $2c_+c_-\ne0$: conjugation gives $c_-=\overline{c_+}$ and the masses are nonconstant. Consequently $u,v$ are independent.

For either family of operators, the map from quadratics $Q$ to the projected components of $xQ$ has rank at least nine by integer evaluations reduced modulo 31, 101 and 181. The nonzero invariant $L$ lies in both kernels since each operator kills linear inputs. There are ten quadratics on the four-dimensional hyperplane, so each kernel is exactly the line through $L$. Resolve $(Q_+,Q_-)$ in the basis $u,v$. The triple operators annihilate its coefficient along $v$ and the pair operators annihilate its coefficient along $u$, proving the assertion. [Projection matrices](ch39-two-step-central-jets.py)

We may now average the kinetic field over simultaneous coordinate permutations in input and output. Denote $p_j=P(x_i^j)_i$ and $V_\pm=P(e^{\pm x_i})_i$. With $\langle\cdot\rangle$ the coordinate mean, the equivariant two-step field at center $z=z_s$ is a sum, for each sign $\epsilon=\pm1$, of
$$
 U_\epsilon\langle e^{-\epsilon x}\rangle V_\epsilon+
 A_\epsilon z^\epsilon V_\epsilon+
 M_\epsilon z^{2\epsilon}\langle e^{\epsilon x}\rangle V_\epsilon+
 D_\epsilon z^{2\epsilon}P(e^{2\epsilon x_i})_i .
$$
Projection removes every output-independent term. The displayed terms account respectively for neutral directed pairs, single steps, same-sign pairs, and doubled coordinates. The negative coefficients are the negatives of the conjugate positive coefficients because of the factor $i$ in the output normalization.

Write $W_\epsilon=U_\epsilon+A_\epsilon z^\epsilon+M_\epsilon z^{2\epsilon}$. In degrees one through four the coefficients of $p_j$ after normalization are common: the cubic contrast is a multiple of $Lx$, and the quartic contrast is a multiple of $Lp_2$ modulo scalar multiples of $x$. Indeed $Q_s$ is invariant and the average of $F_2$ is a multiple of $p_2$. The independence tests for $p_3,p_4$ in the preceding section still apply. Multiplying the four pure coefficients by $j!$ gives power moments of the four harmonics $1,-1,2,-2$ with weights $W_+,W_-,D_+z^2,D_-z^{-2}$ divided by $a_s$. Their Vandermonde matrix is invertible, so every normalized weight is common. The phases $z_s^{\pm2}$ cannot be proportional to three positive masses, hence $D_\pm=0$ and $W_\pm=r_\pm a_s$, with $r_+-r_-=1$ and $r_-=-\overline{r_+}$. The averaged quadratic of $F$ is now $(r_++r_-)p_2/2$, since the invariant part of the linear scalar times $x$ vanishes.

For each sign put $J_\epsilon=U_\epsilon+M_\epsilon z^{2\epsilon}=r_\epsilon a_s-A_\epsilon z^\epsilon$. From $\langle e^{\pm x}\rangle=1+L/2+O(x^3)$, the coefficient of $Lx$ at degree three is $(J_+-J_-)/(2a_s)$ and the coefficient of $Lp_2$ at degree four is $(J_++J_-)/(4a_s)$ modulo scalar multiples of $x$. The respective contrasts give $Q_s/L$ and $(r_++r_-)Q_s/(2L)$. Eliminating $Q_s$ yields
$$
 -r_- A_+\Delta_s(z/a)+r_+ A_-\Delta_s(z^{-1}/a)=0 .
$$
If the two contrast vectors are independent then $A_+=A_-=0$. Since $r_\pm\ne0$, the masses then belong to both spans $\langle1,z^2\rangle$ and $\langle1,z^{-2}\rangle$, whose intersection contains only constants. Otherwise the independence of $z,z^{-1}$ shows that $a_s=p z_s+\bar p z_s^{-1}$ for a nonzero $p$. Let $d=1+2\cos(2\pi/5)$. At the three nodes $z^{-1}=z^2-dz+d$, giving $A_+=r_+(p-d\bar p)$ and $A_-=r_-(\bar p-dp)$. Also $p\Delta_s(z/a)+\bar p\Delta_s(z^{-1}/a)=0$ and neither contrast vanishes. Substitution requires $2p=d(\bar p+p^2/\bar p)$, i.e. $\cos(2\arg p)=1/d$. Positivity of all three $a_s=2\Re(p z_s)$ requires a choice of argument with $|\arg p|<\pi/10$. Hence $\cos(2\arg p)>d/2>1/d$, a contradiction. With unequal logarithmic gradients the cubic contrasts contain $(\Delta_s\rho_1)F_2$ and the projection argument leaves that case open.

## A mass test from the curvature at two centers

Let $m_s=b_s(0)>0$ and $\rho_s=b_s/m_s$. Suppose just two centers $i,j$ have the same logarithmic gradient and their quadratic contrast $Q=\rho_{i,2}-\rho_{j,2}$ equals $hL$, with $L=\sum_k x_k^2/5$ in the preceding formal coordinates. There is no derivative hypothesis on the third center. For unequal masses a fourth-order match requires $h\ne0$. If the chosen centers are the outer pair, it also requires
$$
 m_0=\frac{m_+^2+m_-^2}{m_++m_-}.
$$
In particular, proportional scalar jets through degree two at any pair are impossible when the masses are not all equal.

Write $\delta f=f_i-f_j$. Before averaging, the normalized kinetic differences in degrees two, three and four are $0,hLx,hLF_2+x\delta\rho_3$. Therefore the four pure powers $p_1,\ldots,p_4$ in the averaged vector have common normalized coefficients at the chosen pair, using the independence tests above. The same four-harmonic inversion forces $D_+=D_-=0$ because $z_i^{\pm2}/m_i\ne z_j^{\pm2}/m_j$. At the third center the normalized slope is also $x$; its normalized quadratic kinetic term is $F_2+\rho_{s,1}x$, whose average is independent of $s$ since the average linear scalar vanishes. Thus the first two moments already give $W_\pm=r_\pm m_s$ at **all three** centers, with $r_+-r_-=1$ and $r_-=-\overline{r_+}$.

Let $\beta_0+\beta_1 z+\beta_2 z^2$ interpolate the real $m_s$ at $z=z_s$. By uniqueness $A_+=r_+\beta_1$ and $A_-=r_-\bar\beta_1$. The $Lx,Lp_2$ contrasts at the chosen pair satisfy the last elimination equation in the preceding section with $\Delta_s$ replaced by $\delta$. Since $r_+r_-\ne0$, this gives the pairwise mass condition
$$
 \Im\!\left[\beta_1\left(\frac{z_i}{m_i}-\frac{z_j}{m_j}\right)\right]=0 .
$$
If $h=0$, the two contrasts vanish separately. Hence $\delta(J_+/m)=\delta(J_-/m)=0$, forcing $A_+=A_-=0$. The masses then lie in the intersection of the spans of $1,z^2$ and $1,z^{-2}$, so all three agree.

For the outer pair put $\alpha=2\pi/5$, $c=\cos\alpha$, $s=\sin\alpha$, $U=(m_++m_-)/2$, and $V=(m_+-m_-)/2$. Interpolate the masses as $P+C\cos\theta+D\sin\theta$ so $C=(m_0-U)/(1-c)$ and $D=V/s$. The identity $z^{-1}=z^2-(1+2c)z+(1+2c)$ at the three nodes gives $\beta_1=-cC-i(1+c)D$. Their outer contrast is
$$
 \frac{z_+}{m_+}-\frac{z_-}{m_-}
   =\frac{-2cV+2isU}{U^2-V^2}.
$$
The imaginary part condition yields $CsU=(1+c)DV$ and hence $(m_0-U)U=V^2$, giving the displayed mass relation. For example, positive outer masses $1,2$ require middle mass $5/3$, and the normalized curvatures must still differ. This mass test is necessary. It supplies neither a fourth-order kinetic vector nor a global gap for that example.

## The Wilson gradient contrasts cannot be affine in the mass contrasts

Let $m_s=b_s(0)>0$ and let $g_s=db_s(0)$ in common real residual coordinates on the three lights. A two-step solution with a two-step Wilson scalar requires the three points $(m_s,g_s)$ to be affinely independent. Equal masses are already excluded above. For unequal masses this excludes any dependence $g_s=g_*+m_s v$ with fixed covectors $g_*,v$, including a shared offset $g_*\ne0$.

Write $Ef=(f_++f_-)/2-f_0$, $Of=(f_+-f_-)/2$, $e=Em$, $o=Om$ and $T=eO-oE$. For unequal masses the affine-gradient condition is exactly $Tg=0$. Since $T$ kills constants, masses and gradients, matching $C_s=b_s F$ with $F_1=x$ gives $TC_1=TC_2=0$, $TC_3=Hx$ and $TC_4=HF_2+xTb_3$, where $H=Tb_2$. Neutral frequencies disappear under $T$. The paired cubic rank test above, which used only the charged cubic span, now gives $H=hL$, with $L=\sum_k x_k^2/5$. This permits permutation averaging in both displayed degrees.

Use real residual coordinates in this section. Write the averaged vector as the real part of $P(Az+D z^{\circ2}+M z\langle z\rangle+J z\langle\bar z\rangle)$, with $z_k=z_s e^{ix_k}$ at center $z_s$. The four pure coefficients of $TC$ vanish. Separating charges $1,-1,2,-2$ by the four power moments gives $D T(z^2)=0$. The real functional $T$ on profiles of three centers is nonzero and kills constants, so $T(z^2)\ne0$ since the three squared phases are noncollinear. Thus $D=0$. Write the average of $F_2$ as $f p_2$, $p_2=P(x_k^2)_k$. At all three centers the quadratic average of $b_{s,1}x$ vanishes. The slope and quadratic coefficients now give
$$
 A z_s+M z_s^2+J=(-2f-i)m_s .
$$
In particular $A=(-2f-i)\beta_1$ for the linear coefficient $\beta_1$ of the quadratic interpolation of $m_s$ at $z_s$. The coefficients of $Lx$ in degree three and $Lp_2$ in degree four are $\Im(M z_s^2+J)/2$ and $\Re(M z_s^2+J)/4$, respectively. After applying $T$ they are $h$ and $hf$. Using $T(Mz^2+J)=-ATz$ yields $\Im(\beta_1Tz)=0$. With $\alpha=2\pi/5$, $c=\cos\alpha$, $s=\sin\alpha$, the same interpolation as above gives
$$
 \beta_1=ce/(1-c)-i(1+c)o/s,\qquad Tz=(1-c)o+ise .
$$
Consequently $o^2=ce^2/(1-c)=e^2/\sqrt5$. This forces $e\ne0$.

To eliminate this exceptional mass ratio divide both scalar and kinetic coefficients by $e$ for the moment calculation. The common quotient is unchanged. In these units $e=1$, $o=\rho$, $T=O-\rho E$, and $\rho^2=1/\sqrt5$. The product $\beta_1Tz=(1+2c)\rho$ is real, so $h=(1+2c)\rho/2$ by the cubic coefficient above. For each charged frequency $\ell$ of charge $q=1,2$ let $C_\ell,D_\ell$ be its vector cosine and sine coefficients. Set $a_q=\cos(q\alpha)-1$, $s_q=\sin(q\alpha)$ and define
$$
 w_\ell=-s_q C_\ell-\rho a_qD_\ell,\qquad
 v_\ell=s_qD_\ell-\rho a_qC_\ell.
$$
The five kinetic center zeros imply that both coefficient sums in each charged sector vanish, by the five-point Fourier transform. Also $\sum w_\ell\ell=0$ and $-\sum w_\ell\ell^3/6=hLx$. Here the frequencies comprise the five $x_k$, five $2x_k$ and ten $x_k+x_l$. Each scalar component is uniquely determined by its two sector sums and first and third power moments: the matrix on its twenty coefficients has rank twenty. Thus $w$ is equivariant, since its equations and right sides are equivariant. [Exact evaluation minors](ch39-two-step-central-jets.py)

Subtract the permutation average from each coefficient. In the following equations $w=0$ and $v$ denotes the residual vector of coefficients. Put $t_q=s_q/a_q$. Since $t_1t_2=\rho^2$, $w=0$ gives
$$
 a_q D_\ell=v_\ell/(t_1+t_2),\qquad
 a_q C_\ell=-\rho v_\ell/[t_q(t_1+t_2)].
$$
In addition to its sector sums, $v$ has zero first and second moments by $EC_1=x$ and $TC_2=0$. Therefore the residual of $EC_2=-\sum a_q C_\ell\ell^2/2$ is $K\sum_{\ell\text{ single}} v_\ell\ell^2$, with $K=\rho(t_2-t_1)/[2t_1t_2(t_1+t_2)]$; the sum here is over the five single-step frequencies. Since $EC_2=F_2+(Eb_1)x$, the residual quartic equation $TC_4=hL F_2$ modulo multiples of $x$ becomes
$$
 \frac1{24}\sum_{\ell}v_\ell\ell^4+
 \frac{\sum_k x_k^2}{20}\sum_{\ell\text{ single}}v_\ell\ell^2=J'(x)x .
$$
Indeed $hK=-1/4$ because $(t_2-t_1)/(t_1+t_2)=-1/(1+2c)$.

The sector sums, two lower moments and quartic equation have rank at least 99 on the 80 vector coefficients and 20 coefficients of the cubic $J'$, by evaluation minors at primes 31, 101 and 181. An exact nonzero kernel vector is
$$
 v_{x_k}=-5P e_k,\quad v_{2x_k}=P e_k,\quad
 v_{x_k+x_l}=P(e_k+e_l),\qquad J'=\tfrac16\sum_k x_k^3 .
$$
The degree-one, two and four rows follow by expanding the pair powers as in the coefficient table above. This spans the kernel and is equivariant, so the deviation from the permutation average vanishes. The invertible change from $(C_\ell,D_\ell)$ to $(w_\ell,v_\ell)$ now makes every charged coefficient equivariant.

Return to the original units. The neutral part cancels in $EC$, so $F^*=EC/e$ is equivariant and has derivative the identity. Through degree four $C_s=(e b_s/Eb) F^*$, since $Eb(0)=e\ne0$. Average this identity at each light. The averaged vector still has range two and its three local scalar amplitudes, the averages of $e b_s/Eb$, have the original positive masses and zero gradients by permutation invariance. The common-logarithmic-gradient obstruction above applies to arbitrary analytic local scalar amplitudes and excludes this match. Thus the exceptional mass ratio also fails. A two-step solution, if one exists, must satisfy $(Em)Og-(Om)Eg\ne0$ as a covector. This leaves an explicit nonzero cubic forcing term in the remaining case.

## Reflection of two outer amplitude jets

Suppose the outer masses coincide, and set $R_\pm(x)=b_\pm(x)/b_0(x)$ for $b=-B$. If $R_+(x)$ and $R_-(-x)$ agree through degree two, no two-step kernel matches the full light jets through order four. The common linear ratio term after reflection may be nonzero. This includes every inversion-even Wilson scalar. It also excludes every inversion-odd kinetic vector, even for an unrestricted Wilson scalar. The three-step construction above has both parities.

Put $b_0(0)=1$ by a common scaling and use output coordinates with $dY_0=I$. Write $r=R_\pm(0)>0$. Only $r\ne1$ needs analysis because the three equal masses were excluded above. Let $O_s(x)=[Y_s(x)-Y_{-s}(-x)]/2$ be the odd Fourier part. Under fourth-order matching $Y_s=R_sY_0$ through degree four. Thus
$$
 O_+(x)=\tfrac12[R_+(x)+R_-(-x)]O_0(x)+O(|x|^5).
$$
The omitted product contains a ratio difference of order three and the even part of $Y_0$ of order two. For an inversion-even scalar the reflection hypothesis holds to all orders. For an inversion-odd kinetic vector $Y_0$ is odd and $Y_+(x)=-Y_-(-x)$. Matching then gives $(R_+(x)-R_-(-x))Y_0(x)=O(|x|^5)$, which forces the ratio difference to vanish through degree three since $dY_0=I$. This gives equal outer masses as well.

Let $t=2\cos(2\pi/5)$, so $t^2+t=1$, and put $c_2=-(1+t)/2$. For each component $j$ of $O$ there are thirty sine coefficients: five single frequencies, five doubles, ten sums of distinct coordinates, and ten differences. The charges are respectively $1,2,2,0$. Form their degree-$d$ moments $U_d,C_d,S_d$ by summing each coefficient times $\ell(x)^d/d!$ with charge weights $(1,1,1)$, $(1,t/2,c_2)$ and $(0,1,t)$, in charge order $0,1,2$. Write $\sin(2\pi/5)h(x)$ for the common linear term of the reflected ratios. The five center zeros give two zero charged-sector sums. Through degree three the odd equations give
$$
 U_1=x_j,\quad C_1=rx_j,\quad -S_2=h x_j,
 \quad rU_3-C_3\equiv0\pmod{x_j}.
$$
The necessary quartic residual $Q_j=S_4+hU_3$ also vanishes modulo $x_j$. The first four equations, including the two sums, comprise a square system of size thirty: after $x_5=-\sum_{i=1}^4x_i$, ten cubic monomials omit $x_j$. Only these ten rows involve $r$ in the coefficient matrix. At $r=1,c_2,2$ its ranks over $\mathbb Q(t)$ are respectively $24,26,30$ for $j=1,4$. The determinant, of degree at most ten, is therefore a nonzero constant times $(r-1)^6(r-c_2)^4$. In particular, for the positive $r\ne1$ in question each residual is determined and polynomial of degree at most two in $h$. [Exact rational block elimination](ch39-two-step-reflected-jets.py)

Write $h(x)=\sum h_i x_i$, with coefficients defined up to a common additive constant. At $x=(2,1,-3,0,0)$ let $q(h)=Q_4(x)$. For any admissible $h$, permuting its five coefficients preserves admissibility by relabeling coordinates in the kernel, so $q$ vanishes on its whole orbit. The polynomial $(1-(12))(1-(34))q(h)$ is antisymmetric under both disjoint swaps and has degree at most two. It is therefore a constant times $(h_1-h_2)(h_3-h_4)$. Evaluation at $h=x_1+x_3$ gives the constant $(84+63t)/(5(r-1))$, which never vanishes. Relabeling shows that all such disjoint differences have zero product. Thus at least four of the five coefficients are equal: any unequal pair leaves a constant triple, and both endpoints cannot differ from that triple without producing disjoint unequal pairs. After permuting coordinates, $h=ax_1$.

Put $K=49(1+2t)/125$. The first component at $(0,2,1,-3,0)$ and the fourth component at $(2,1,-3,0,0)$ now give
$$
 0=K(r-1)-49a/25,\qquad
 0=K(r-1)+21a/25-\frac{56+42t}{5(r-1)}a^2 .
$$
To verify these identities and the disjoint-swap coefficient, the replay solves the system in the rational two-dimensional representation of $\mathbb Q(t)$ at $r=2,\ldots,13$. After multiplication by the determinant the identities have degree at most eleven in $r$ by Cramer's rule. The asserted denominators divide the determinant. The three values $a=-1,0,1$ determine each polynomial in $a$. The first identity fixes $a=(1+2t)(r-1)/5$. The second then has right side $-(42+14t)(r-1)/25\ne0$, proving the obstruction. Unrestricted scalar and kinetic fields can violate the reflected quadratic condition, in which case the discarded product can contribute at order four.

## A gapped example with affinely independent light data

Three distinct masses and affinely independent mass-gradient data can coexist with a two-step full cubic match and a scalar dispersion match through degree four. For the following scalar, however, **either** comparison of the middle light with an outer light already excludes every nonzero two-step kinetic component satisfying the five center zeros at fourth order.

Let $c=\cos(2\pi/5)$, $\phi=1+2c$, $\epsilon=\lambda=1/1000$, $\gamma=c\epsilon$ and $\nu=(125-c)\epsilon/2$. Write $u=\langle z\rangle$, $V=Pz$, $Q=z_1-z_2$, $d=1-|u|^2$, $E=\langle z^2\rangle-u^2$, $w=1-\Re u$. Set
$$
 H=w(w-1+c)-\tfrac14\Re E+(\tfrac14-c/2)d,\qquad S=\epsilon Q-i\bar Q,
$$
and take the real two-step fields
$$
 \begin{aligned}
 b=-B&=1-H+\epsilon\Im(u^2)-64d+\nu\Im E-\lambda\Im(uS),\\
 Y&=\Im\{[(1+i\gamma\phi)\bar u-i\gamma(1+\phi)+i\gamma u]V\}
               +\lambda\Re(SV).
 \end{aligned}
$$
The light values are $m_s=1+\epsilon\sin(4\pi s/5)$. In common residual momentum $x$, put $\ell=x_1-x_2$, $L=\langle x^2\rangle$, and $p_j=P(x_k^j)_k$. The raw scalar gradients are $g_s=-\lambda\epsilon\cos(4\pi s/5)\ell$. The two outer gradients coincide and differ from the middle gradient. Since the outer masses differ, $(m_s,g_s)$ are affinely independent. Both heavy amplitudes are negative: there $H=5/4+5c/2$.

For the Taylor calculation first omit the terms containing $\lambda$. At a light phase $v$, the weight
$$
 1+i\gamma\phi-i\gamma(1+\phi)v+i\gamma v^2=m_s
$$
by interpolation at the three fifth-root nodes. The linear, quadratic and cubic kinetic terms are then $m_s x$, zero, and $-m_s p_3/6-(1-\gamma\sin(4\pi s/5))Lx/2$. The quadratic term of $H$ vanishes at each light: substituting the center cosine $c_s=1$ or $c$ gives $(2(1-c_s)-(1-c))c_s/2+\cos(4\pi s/5)/4+1/4-c/2=0$. Thus the scalar quadratic term is $[-64-(\epsilon+\nu)\sin(4\pi s/5)]L$.

For the terms with $\lambda$, put $W=\epsilon v^2+i$, $Z=\epsilon v^2-i$, and $\ell_2=x_1^2-x_2^2$. The scalar increment contributes $-\lambda\Re(W)\ell$ and $\lambda\Im(Z)\ell_2/2$ in degrees one and two. The added kinetic quadratic is the scalar linear increment times $x$. Its cubic is $\lambda[\Im(W)\ell p_2+\Im(Z)\ell_2x]/2$. Since $\Im W=m_s$, division gives a common jet at all three lights,
$$
 F_s=Y_s/b_s=x-\tfrac16p_3+\tfrac{127}{2}Lx+\tfrac\lambda2\ell p_2+O(|x|^4).
$$
The full overlap matrix hence agrees through degree three. Its scalar dispersion $2-2(1+\|F_s\|^2)^{-1/2}$ agrees through degree four, since its linear derivative at $F=0$ vanishes. For fixed $b$, form the 75 rows consisting of five center zeros and the 70 coefficients through degree four of $b_0 f_s-b_s f_0$ on the 61 two-step frequencies. For $s=1$ and $s=-1$ separately, these rows have rank 61 over both residue fields of orders 101 and 181. Thus over characteristic zero even that single pair permits only $f=0$. The replay also checks the cubic contrasts of the specified kinetic vector. [Fourier coefficients and exact minors](ch39-two-step-central-jets.py)

For the global gap, $|E|\le d$ by the triangle inequality on $\langle(z-u)^2\rangle$. When $d\ge1/4$ one has $|H|<7$ and $b<-1$ directly. For $0<d\le1/4$ put $r=|u|$, and measure vector size by root mean square over the five components. After rotating the phases by $\bar u/r$, their real parts have mean $r$ and variance at most $5(1-r)^2$: the nonnegative deficits from one sum to $5(1-r)$. Consequently $\|\Im(\bar u V)\|_{\rm RMS}\ge r\sqrt{d-5(1-r)^2}>\sqrt d/2$. The other kinetic terms have RMS at most $[\gamma(2+2\phi)+2\lambda(1+\epsilon)]\sqrt d<\sqrt d/100$. For $d\ge10^{-4}$ in this region this gives $\|Y\|>1/300$.

If $d<10^{-4}$, each phase is within $\sqrt{5d}+1-r$ in chord distance of $u/r$. Its principal angular offset is therefore at most $2.3\sqrt d$. The product of phases is one, so adding the mean angular offset to $\arg u$ gives a uniform fifth-root center $v$ modulo $2\pi$. Hence $|u-v|\le d+2.3\sqrt d$. The scalar formula and the derivative bound $|2w-1+c|\le4$ give $|b-b(v)|\le(4+2\epsilon)|u-v|+(65+|\nu|)d+2\lambda(1+\epsilon)<1/4$, whereas $|b(v)|>0.99$ at every center. The positive kinetic bound for $0<d\le1/4$ excludes additional light zeros there. The kernel has gap at least $1/300$, exactly three positive-orientation nondegenerate overlap zeros, and two heavy centers with overlap $2I$.

## A cubic rank test using only light masses and gradients

Normalize $b_0(0)=1$ and write $x=ik$ for the formal residual coordinates. Let $m_s$ be the two outer masses and $i a_s$ the linear terms of $b_s/b_0$, with $a_s$ real covectors. At unequal positive masses, fourth-order matching requires the following cubic matrix to have rank at most 262. Its generic rank is 263 on the full parameter space and on each of the three strata where exactly one pair of masses coincides. Thus generic first-order scalar data exclude *every* choice of the scalar's higher coefficients.

Use the inverse common velocity and the factor $i$ on the kinetic output to give the unit slope $x$. For each component let $Z$ have 61 complex frequency coefficients. Add a common slope scale $\lambda$ and two unknown homogeneous quadratics $H_s$. Set $Z_{0,0}=0$, $Z_{0,1}=\lambda x$, and impose through degree three
$$
 Z_s-m_s Z_0-i a_s Z_0-H_s x=0,\qquad s=+,- .
$$
The product uses the linear polynomial $a_s(x)$. The four vector components give 300 rows and 265 columns. A physical match supplies a solution at $\lambda=1$. No heavy-center condition is needed in the matrix.

**Two complex solutions.** Write $v_s=\exp(2\pi i s/5)$. Choose a complex one-step scalar $f$ so that $v_sf_s(0)=A v_s+\beta v_s^2+\gamma=m_s$, also at $s=0$ with $m_0=1$. The three interpolation nodes determine $A,\beta,\gamma$. The linear term of $v_s f_s$ is $v_s^2 U+V$, where $U,V$ can be chosen arbitrarily: add zero-sum coefficient arrays to the positive and negative one-step frequencies of $f$. Put $d_s=1-m_s$ and solve
$$
 i a_s=(v_s^2-m_s)U+d_s V .
$$
Its determinant is nonzero: the complex numbers $v_+^2-1$ and $v_-^2-1$ are real-linearly independent and $(d_+,d_-)\ne0$. Now $Z^+=f Pz$ has normalized scalar ratio $R_s^+=v_s f_s/f_0$ relative to its central vector. Its conjugate partner on the real torus is $Z^-=-\overline{f Pz}$ with ratio $R_s^-$. Both have unit slope, the given masses and the given linear scalar terms. Write $h_s^\pm$ for their quadratic ratio terms. Their central kinetic quadratic terms differ by $p=P(x_i^2)_i$ modulo multiples of $x$, by expanding $P e^{\pm x}$. They give independent solutions, so rank is at most 263.

At rank 263 any unit-slope solution is $uZ^++(1-u)Z^-$. For a physical vector, multiplication by $i$ in the normalization makes the chosen vector anti-real on the real torus, hence $1-u=\bar u$ and $u(1-u)>0$. The cubic equations fix $H_s=u h_s^++(1-u)h_s^-$. At degree four the unknown relative scalar cubic multiplies $x$. Wedge with $x$ to eliminate this term. Expanding each exact relation $Z_s^\pm=R_s^\pm Z_0^\pm$ then gives $u(1-u)(h_s^+-h_s^-)x\wedge p=0$. Since $x\wedge p$ is a nonzero polynomial, both outer quadratic differences must vanish.

**Why the two differences cannot vanish.** Write $L=\langle x^2\rangle$, $R=2\Re(U+V)$ and $\kappa_s=\Im[(v_s^2-m_s)\beta+d_s\gamma]$. Expansion of the scalar quotient gives
$$
 (h_s^+-h_s^-)/i=(a_s-2d_s\Im V)(p)+\kappa_s L-a_s(x)R(x).
$$
Indeed the quadratic term of $v_s f_s$ is $[(\beta v_s^2+\gamma)L+(v_s^2U-V)(p)]/2$ and dividing by $f_0$ subtracts $ia_s(U+V)$. Set $T=(d_-,-d_+)$ and $g=Ta$. The case $g=0$ is the affine mass-gradient case excluded above: subtracting $m_s db_0$ in the relative gradient only adds a multiple of $d_s$ to the raw gradient contrasts. Otherwise the slope system shows $U$ is a complex multiple of $g$. Taking its real part at an index with $d_s\ne0$ also makes $R$ a real multiple of $g$.

If both displayed differences vanish, applying $T$ yields $g(p)+(T\kappa)L=g(x)R(x)$, a diagonal quadratic form of restricted rank at most one on $\sum x_i=0$. A nonsingular diagonal form on five coordinates has restricted rank at least three. When a diagonal entry is zero, that coordinate can absorb the sum constraint and the restricted rank equals the number of nonzero entries. Hence at most one diagonal entry survives, and $g$ is proportional to one coordinate $x_j$. On $x_j=0$, the two original diagonal equations now vanish on the zero-sum space of the other four coordinates. A diagonal form vanishing there has all four entries zero, by the same restriction argument. Thus $a_s-2d_s\Im V$ is proportional to $x_j$. The slope equation modulo $x_j$ gives $a_s=d_s\Im V$ there, so $V$ and both $a_s$ are proportional to $x_j$.

Identify these covectors with their coefficients on $x_j$. Comparison of $x_j^2$ gives $a_s(1-R)=2d_s\Im V$. Applying $T$ gives $R=1$ and hence $\Im V=0$. Comparison of $L$ then gives $\kappa_s=a_s$. With $U=P_0+iQ_0$, the real and imaginary parts of the slope equations become
$$
 m_s=1+2\Re[(v_s^2-1)U],\qquad a_s=\Im[(v_s^2-m_s)U].
$$
For $\phi=1+2\cos(2\pi/5)$ the identity $v_s^{-2}=1-\phi v_s+\phi v_s^2$ at the nodes gives $\beta=U+\phi\bar U$, $\gamma=1-U$. Therefore $\kappa_s=a_s$ reduces to
$$
 \phi P_0\sin(4\pi s/5)-\phi Q_0\cos(4\pi s/5)-Q_0+(1+\phi)Q_0 m_s=0 .
$$
If $Q_0\ne0$, averaging the outer equations forces $(m_++m_-)/2=(1-\phi)/(2(1+\phi))<0$. If $Q_0=0$ the sine term forces $P_0=0$, and the masses would all equal one. These contradictions exclude rank 263 throughout the positive unequal-mass domain.

The matrix has polynomial entries in the masses and gradients. At $(m_+,m_-)=(2,3),(2,2),(1,2),(2,1)$ with $a_+=(1,2,3,4)$ and $a_-=(3,4,1,2)$ its rank is 263 at both primes 101 and 181. Each sample gives a nonzero characteristic-zero minor on its own stratum. The remaining locus of rank at most 262 is therefore a proper algebraic subset in each case. Whether any such point has a real physical fourth-order lift remains open. [Cubic coefficient matrices and minors](ch39-two-step-central-jets.py)

## Projective directions of the relative Wilson gradients

For a nonempty Zariski-open set of normalized mass pairs $(m_+,m_-)$ on each of the four unequal-mass strata, physical fourth-order candidates occupy a set of codimension at least three in the projective space $\mathbb P^7$ of relative-gradient directions. All magnitudes along an excluded direction are ruled out. The open subsets include $(2,3),(2,2),(1,2),(2,1)$, respectively. Here the five center zeros, including the two heavy zeros, are imposed.

Consider the difference of two cubic solutions with the same unit velocity and the same coefficient of $x_2^2$ in the first component of $Z_{0,2}$. The two complex solutions $Z^+,Z^-$ above span the prescribed slope and this coefficient: their quadratic difference is $P(x_i^2)_i$ modulo multiples of $x$, and its first component has a nonzero $x_2^2$ coefficient after $x_5=-\sum_{i\le4}x_i$. The difference has zero slope and zero value at each light and vanishes at the heavy centers. Let $M$ be the 300-row cubic matrix above with gradients set to zero and the slope column removed. Append the eight heavy center-zero rows and the row setting the selected quadratic coefficient to zero. The resulting $309\times264$ matrix is independent of the gradient direction. Its column rank is 264 at all four displayed mass pairs at primes 101 and 181.

For nonzero gradients the only additional term in this homogeneous difference system is the cubic vector $(i a_s Z_{0,2})_{s=\pm}$. The radial part $x\ell(x)$ of $Z_{0,2}$ can be absorbed into the relative scalar quadratics $H_s$, since $a_s(x)x\ell(x)$ is radial. Choose these four radial coordinates to cancel the monomials $x_1x_k$ in the first component. Its $x_2^2$ coefficient vanishes by the normalization just imposed. Thus 35 free vector-quadratic coordinates remain. Treating them as independent variables gives 35 new columns $N(a)$, linear in the eight entries of $a=(a_+,a_-)$. If $[M,N(a)]$ has full column rank 299, the 35 free variables and the kinetic difference vanish. All cubic solutions with five center zeros are then combinations of $Z^+,Z^-$; the quartic contradiction of the preceding section applies. This rank test is homogeneous in $a$, so it excludes the entire nonzero ray and permits arbitrary higher scalar jets.

On each mass chart with a nonzero 264-row minor, quotient the 309 equations by the column space of $M$. The problem reduces to full column rank of a $45\times35$ matrix of linear forms in $a$. In the four independent residual coordinates for each of $a_+$ and $a_-$, restrict it to the projective plane spanned by the following three rows,
$$
 \begin{pmatrix}
 1&-4&-3&-1&-2&-4&0&0\\
 4&0&2&2&1&-2&-3&1\\
 0&1&-4&-4&2&-4&0&-1
 \end{pmatrix}.
$$
Multiply the 45 polynomial rows by all 28 degree-six monomials in the three plane parameters. Their coefficients form a square matrix on the $35\cdot36=1260$ vector monomials of degree seven. Its rank is 1260 at the two primes for all four mass pairs. The modular left annihilator of $M$ lifts on a chart where its pivot minor is nonzero, by solving that same minor over the cyclotomic field. Hence these full-rank certificates apply in characteristic zero. They persist on a nonempty Zariski-open mass set on every stated stratum. [Projective coefficient replay](ch39-two-step-central-jets.py)

For any nonzero point in the plane some degree-seven monomial is nonzero. Surjectivity of the coefficient matrix puts that monomial times each of the 35 coordinate vectors in the polynomial row span, so evaluation gives rank 35 everywhere on the complex projective plane. The closed rank-deficient set in $\mathbb P^7$ is disjoint from this plane, hence has dimension at most four by the projective dimension theorem. The zero-gradient case was excluded above. No assertion about all positive mass profiles follows from these four nonzero minors; actual quartic lifts in the remaining directions are open.

## A candidate must bend transversely in its central quadratic

On a nonempty Zariski-open mass set in each of the four unequal-mass strata, every physical two-step match through fourth order must have a transverse central kinetic quadratic on at least one of the ten pair-circle directions. The four sample pairs are again $(2,3),(2,2),(1,2),(2,1)$ with middle mass one. In the common light velocity frame let $S(x)=Z_{0,2}(x)$ denote the homogeneous quadratic. The excluded case is $S(w)\in\mathbb Cw$ at all ten $w=2\mathbf1-5(e_i+e_j)$. Arbitrary relative gradients and higher scalar coefficients are allowed.

The quadratic of each reference solution $Z^\pm$ is a radial term $x\ell(x)$ plus a multiple of $P(x_i^2)_i$. For a pair direction the coordinates take the two values $2,-3$, which satisfy $t^2=6-t$. Hence $P(w_i^2)_i=-w$, and both reference quadratics are longitudinal on every pair direction. Subtract the reference combination matching the unit velocity and the distinguished quadratic coefficient as in the preceding test. The residual still obeys all ten longitudinal conditions. Subtracting a radial quadratic from its free part preserves them as well.

For each $w$ impose the three equations $w_1 S_j(w)-w_j S_1(w)=0$ for $j=2,3,4$ in the four independent tangent coordinates. Evaluate these on the 35 nonradial coefficients of the residual with the distinguished coefficient set to zero. Their $30$-row matrix has rank $30$, leaving five amplitudes $u_1,\ldots,u_5$. Also impose these $30$ equations directly on the kinetic Fourier coefficients by evaluating their central quadratic. The resulting constant matrix has $339$ rows and rank $264$. Passing to its left nullspace gives $75$ bilinear equations in $u$ and the eight relative-gradient coefficients $a$. Multiplication of these equations by each $u_i$ gives $375$ rows on the $120$ monomials $u_i u_j a_k$ with $i\le j$. At each of the four mass pairs this matrix has column rank $120$ over both primes 101 and 181. The kernel bases lift on the corresponding nonzero pivot minors, so the result holds in characteristic zero on the indicated open sets. [Exact quadratic and bilinear rank calculation](ch39-two-step-central-jets.py)

Every product $u_i^2a_k$ must therefore vanish. For nonzero $a$ all five amplitudes vanish, and the full column rank of the constant matrix forces the residual kinetic field to vanish. The only cubic solutions with longitudinal central quadratic are then the two-reference span, which fails the real quartic comparison by the unequal-mass argument above. The zero-gradient case has the common logarithmic gradient obstruction. Hence a candidate at these masses must leave its velocity line already at quadratic order. A transverse quadratic at one or more directions still requires the complete fourth-order and global tests.

## Finite gradient magnitudes on each exceptional direction

Fix positive unequal masses on one of the open charts where the constant matrix $M$ of the projective test has column rank $264$. On every fixed nonzero projective gradient direction there are at most $35$ nonzero magnitudes permitting an additional cubic kinetic solution beyond the two reference solutions. This is a bound on necessary candidates for a physical fourth-order match, allowing arbitrary higher Wilson coefficients.

Choose a real representative $v\in\mathbb R^8$ for the two relative gradients and write them as $t v$. Include the factor $i$ from $x=ik$ in the gradient matrix $N(v)$. Subtract from a putative solution the combination of the two reference solutions with the same velocity and distinguished quadratic coefficient. Write $y$ for its four kinetic coefficient tables and two corrected scalar quadratics. Let $E$ map these $264$ entries to the $35$ free coordinates of the residual central vector quadratic after radial subtraction. Explicitly, for component $j$ and monomial $x^\beta$ subtract the coefficient of $x^{\beta-e_j+e_1}$ in the first component when $\beta_j>0$. This removes $x\ell(x)$ with $\ell$ read from the monomials divisible by $x_1$ in the first component. Its contribution $i t v_s(x)\ell(x)x$ is absorbed into the two scalar quadratics in $y$. The homogeneous cubic equations are consequently equivalent to
$$
 My=tN(v)q,\qquad q=Ey.
$$
They include the five center zeros and the subtraction normalizations.

Choose any nonsingular $264$-row minor of $M$ and solve its rows of $MA=N(v)$ to obtain a $264$ by $35$ matrix $A$. Put $P=N(v)-MA$ and $K=EA$. A nonzero residual at $t\ne0$ exists precisely when some $q\ne0$ satisfies $Pq=0$ and $Kq=t^{-1}q$. In the forward direction the minor forces $y=tAq$. In the reverse direction this assignment solves all rows and satisfies $Ey=q$. If $q=0$, injectivity of $M$ forces $y=0$. Thus the only possible magnitudes are roots of $\det(I-tK)$, a polynomial of degree at most $35$ with constant term one. The retained eigenvectors must still lie in $\ker P$. A sharper count is $\dim\ker P$, since eigenspaces for distinct eigenvalues are linearly independent. Equivalently form the largest $K$-invariant subspace in $\ker P$ by intersecting the kernels of $P K^j$ for $0\le j<35$. Cayley–Hamilton suffices for this finite test.

The cubic residual condition is algebraic in the affine gradient variables, by the minors of $M-N(a)E$. Its nonzero points project to the preceding set of projective gradient directions of dimension at most four. The fibers are finite by the magnitude test. Thus the complex algebraic candidate set of nonzero gradients has dimension at most four in the eight-dimensional affine gradient space, on the mass charts for which the projective bound holds. The zero-gradient obstruction applies separately. This dimension conclusion concerns the necessary residual condition used for real physical candidates and gives no existence assertion.

For a concrete comparison take the gradient direction $v_s=(m_s-1)(1,0,0,0)$. At sample masses $(2,3),(1,2),(2,1)$ the stacked matrices $P,PK$ have rank $35$ at both primes, so this direction admits no extra cubic solution at any magnitude over characteristic zero. In these modular computations $P$ alone has rank $30$. The replay also checks the full and reduced nullities at three scales for all four sample masses. [Quadratic extractor and reduced spectral test](ch39-two-step-central-jets.py)

## Iterated consistency cuts the gradient dimension

On nonempty mass opens containing $(2,3),(1,2),(2,1)$ in their respective strata, the exceptional gradient directions have dimension at most one. On a nonempty open of the equal-outer-mass stratum containing $(2,2)$ they have dimension at most three. The same bounds hold for nonzero affine gradients of additional cubic solutions since the possible magnitudes on each direction form a finite set.

Use $P(a)$ in 45 independent cokernel coordinates of $M$ and the quadratic transfer $K(a)$ from the nonsingular row minor above. Both depend linearly on the eight gradient entries. Any surviving eigenvector belongs to the kernel of each $P(a)K(a)^j$, in particular for $0\le j\le3$. The locus where these four stacked blocks have rank below 35 is projectively closed. Each row is homogeneous, so all maximal minors are homogeneous even though different blocks have different degrees.

Restrict $a$ to a linear space with coordinates $h_1,\ldots,h_n$. Multiply every row of $P K^j$ by all monomials of degree $3-j$ in these coordinates. The resulting coefficient matrix $C$ has columns indexed by a quartic monomial and one of the 35 vector entries. At $(2,2)$ use the four independent integer vectors in the replay. The matrix has $1575$ rows and full column rank $1225$. At any nonzero slice point some pure fourth power is nonzero. Its product with every coordinate row is in the polynomial row span, so the stack at that point has rank 35.

At the other three mass samples use six independent slice vectors. Here $C$ has $3780$ rows, $4410$ columns and row rank $3780$. Let $W$ be a matrix whose 630 columns form a basis of its kernel. If some nonzero $q$ annihilates all the rows at $h\ne0$, then the nonzero column $(h^\alpha q)_{|\alpha|=4}$ is $W u$ for some $u\ne0$. For each $i$, extract from $W$ the blocks indexed by $\beta+e_i$ for all cubic $\beta$, obtaining $B_i$. The column $B_i u$ equals $h_i(h^\beta q)_{|\beta|=3}$. The matrix $B_6$ has column rank 630, so $h_6\ne0$. Choose its left inverse $L$ by a nonsingular row minor and put $T_i=L B_i$ for $i<6$. Consequently
$$
 T_i u=(h_i/h_6)u,\qquad (B_i-B_6T_i)u=0,\qquad (B_2T_1-B_1T_2)u=0 .
$$
The last identity follows from $h_2h_1=h_1h_2$. The five difference blocks together with this last block have full column rank 630. They exclude every such $u$.

Both primes 101 and 181 certify all the ranks for the corresponding mass samples. The pivot minors defining the bases and inverses lift to characteristic zero and remain nonzero on an open neighborhood in each mass stratum. The stack's closed rank-deficient locus in $\mathbb P^7$ is thus disjoint from a projective five-space on three of the mass opens, and from a projective three-space on the equal-outer-mass open. The projective dimension theorem gives the stated bounds. Physical fourth-order lifts on the surviving sets and the mass parameters outside these opens remain unresolved. Run the two-step script with NumPy and python-flint for the complete certificate. [Exact slice vectors and coefficient ranks](ch39-two-step-central-jets.py)

## Equal outer masses force a finite set of gradient differences

Fix equal outer light masses $m_+=m_-=m$ with $m_0=1$. On a nonempty Zariski-open subset of this stratum containing $m=2$, only finitely many values of the four-component half-difference $d=(a_+-a_-)/2$ can give a cubic solution beyond the two reference fields. The assertion is uniform in the half-sum $h=(a_++a_-)/2$, and $d=0$ is excluded. The mean can still vary on the remaining fibers.

In the homogeneous residual system $M y=N(a)q$ with $q=Ey$, split the kinetic frequency table into its even and odd parts under $z\mapsto z^{-1}$. This involution sends the jet at $(s,x)$ to the jet at $(-s,-x)$. Since the masses coincide, $M$ respects the involution. The two quadratic scalar corrections in the cubic terms $H_s(x)x$ transform by $H_s\mapsto-H_{-s}$. All central quadratic coefficients come from the even kinetic field. Hence the radial-subtracted readout $q$ depends only on the even unknown $y_e$. Its forcing occurs only in degree three and is odd in $x$, so the difference of the two gradients drives the even sector and the mean drives the odd one. In particular the equations have the form
$$
 M_e y_e=N_e(d)q,\qquad q=E_e y_e,\qquad M_o y_o=N_o(h)q.
$$
Here the common scalar factor $i$ is included in the forcing. There are $4\cdot31+10=134$ even unknowns and $4\cdot30+10=130$ odd ones. The two restrictions of the injective constant matrix are injective. If $d=0$, then $y_e=0$, hence $q=0$ and $y_o=0$ for every $h$. Conversely any nonzero even solution gives an extra cubic solution at $h=0$ by taking $y_o=0$. For any fixed even solution the permitted means are exactly the linear space of $h$ for which $N_o(h)q$ lies in the image of $M_o$. Physical reality and fourth-order matching impose further constraints.

At nonzero $d=t v$, solve an invertible $134$-row minor of $M_e$ as in the magnitude test. It gives $P_e(v)q=0$ and $K_e(v)q=t^{-1}q$ on the 35 quadratic coordinates. On a fixed direction at most 35 nonzero magnitudes can satisfy the even equations. The projective directions themselves form a finite candidate set: take 15 independent linear consistency rows in $P_e$ and stack $P_e K_e^j$ for $0\le j\le10$. Each row is homogeneous in the four coordinates of $v$. On a three-coordinate linear slice multiply the degree-$(j+1)$ rows by every monomial of degree $10-j$. At $m=2$ the resulting $4290$ by $2730$ matrix on degree-eleven vector monomials has full column rank modulo 101. A second slice gives the same full rank modulo 181. Each certificate uses a nonsingular pivot minor and lifts on an open mass chart. At every nonzero slice point some pure eleventh power is nonzero, which forces the stacked matrix to have rank 35 there. Its closed rank-deficient locus in $\mathbb P^3$ is disjoint from a projective plane and therefore has dimension at most zero. Together with the magnitude bound, this proves finiteness of all admissible affine differences, including for unrestricted means. The certificate gives no physical fourth-order lift at an exceptional difference. [Inversion sectors and exact plane certificates](ch39-two-step-central-jets.py)
