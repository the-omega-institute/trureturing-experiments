# A directional test for fourth-order matching of two-step chiral kernels

On the four-torus $\prod_{j=1}^5z_j=1$, write $\alpha=2\pi/5$ and $b_s(k)=-B(s\alpha\mathbf1+k)$. The three light values $b_s(0)$, $s=0,\pm1$, are positive. The kinetic vector $Y$ vanishes at all five centers, with a nonsingular linearization at the three lights. In a gapped kernel the full normalized overlap jet at a light is analytically equivalent to the jet of $Y_s/b_s$. Matching through degree four thus requires $Y_s(k)=[b_s(k)/b_0(k)]Y_0(k)+O(\|k\|^5)$. [Four-dimensional setup and existing low-rank necessary condition](ch39-three-step-fifth-jet.md)

## Ten scalar tests with unrestricted transverse coefficients

Choose any permutation $w$ of $(2,2,2,-3,-3)$ and parameterize the circle by $k=tw$, $z=e^{it}$. It passes through center $s$ at $t_s=3s\alpha$ since $3w_i\equiv1\bmod5$. The one-step frequencies on this circle are $0,\pm2,\pm3$. Their pair sums fill $[-6,6]\cap\mathbb Z$. Hence each component of a two-step $Y$ restricts to $z^{-6}(z^5-1)P(z)$, with $\deg P\le7$, since it vanishes at the five fifth roots. Some component has $P(1)\ne0$ by invertibility of the central velocity.

Put $\xi_s=e^{it_s}$ and $r_s(t)=b_s(tw)/b_0(tw)$. The degree-four match gives
$$
 \xi_s^{-1}P(\xi_s e^{it})-r_s(t)P(e^{it})=O(t^4),\qquad s=\pm1 .
$$
Here the phase prefactor is $\xi_s^{-6}=\xi_s^{-1}$ and division by the common simple zero loses one order. Write $r_s^{[h]}=i^{-h}(d/dt)^h r_s(0)$. The eight linear equations for the coefficients of $P$ have matrix
$$
 M_{(s,d),j}=\xi_s^{j-1}j^d-\sum_{h=0}^d\binom dh r_s^{[h]}j^{d-h},
 \quad s=+1,-1,\quad 0\le d\le3,\quad 0\le j\le7,
$$
where $0^0=1$. Thus $\det M$ must vanish for each of the ten choices of the two positions carrying $-3$. The test uses the scalar jets alone and permits arbitrary kinetic coefficients in word range two.

## Constant relative three-jets and unequal masses

If both relative amplitudes on even one circle are constant through cubic order, the matrix there reduces to $j^d(\xi_s^{j-1}-r_s(0))$. Write $m=b_0(0)$, $m_+=b_+(0)$, $m_-=b_-(0)$, $u=m_+-m$, $v=m_--m$ and $q=(\sqrt5-1)/2$. Then
$$
\frac{m^4\det M}{90000}
=m^2[A(u^2+v^2)-Duv]
 +m[B(u^3+v^3)-Euv(u+v)]
 +C(u^4+v^4)-Fuv(u^2+v^2)+Gu^2v^2,
$$
where $(A,B,C,D,E,F,G)=(170+85q,111+72q,34+21q,275+210q,72+79q,46+25q,50+13q)$. At $m=1$ the determinant has degree at most four in each outer mass by multilinearity in the corresponding four rows. Exact determinants at all 25 outer pairs in $\{0,1,2,3,4\}^2$ over $\mathbb Q(e^{2\pi i/5})$ verify the identity by interpolation. Rescaling all masses gives the displayed homogeneous expression.

To check its sign in the entire positive cone, write the sorted masses as $a,a+b,a+b+c$ with $a>0$, $b,c\ge0$. In every assignment to the three light centers, the twelve nonzero coefficients of the homogeneous polynomial in $a,b,c$ are at least $13-21q>0$. Both $a^2b^2$ and $a^2c^2$ occur. Thus all positive unequal mass triples give positive determinant and exclude the match on that circle. Equal masses yield zero, and the restricted kinetic profile $\sin(5t)$ has a nonzero slope and identical center jets there. [Exact determinants, sign checks and restricted frequency enumeration](ch39-two-step-directional-curves.py)

The flat scalar profiles in the obstruction can occur with arbitrary positive light masses and arbitrary transverse gradients. Prescribe each light value and zero derivatives through order three there. A degree-eleven polynomial interpolates the twelve complex Hermite conditions on $z^6 b(z)$ at the three distinct light roots. Multiplying by $z^{-6}$ and taking the real part yields the prescribed real jets with frequencies in $[-6,6]$. Subtract a sufficiently large multiple of $\prod_{s=0,\pm1}(1-\cos(t-t_s))^2$ to make $b$ negative at the two heavies while preserving all prescribed jets. Each frequency lifts to a word of length at most two by the pair-sum calculation. For indices $i,j$ in the same block of $w$, the terms $\sin(\theta_i-\theta_j)$, $\sin\theta_i-\sin\theta_j$ and $\cos\theta_i-\cos\theta_j$ vanish on the circle. Their gradients in direction $e_i-e_j$ have coefficients $1,\cos(s\alpha),-\sin(s\alpha)$ at the light centers. These three profiles are independent, and the within-block differences span the tangent space orthogonal to $w$. This realizes arbitrary transverse scalar gradients without changing any circle reading. The general kinetic matching problem with nonconstant directional relative jets remains open.

## How much directional variation is necessary?

Normalize $b_0(0)=1$ and put $\delta=((m_+-1)^2+(m_--1)^2)^{1/2}$. On each of the ten circles let $J=\max_{s=\pm 1,\,1\le h\le3}|r_s^{(h)}(0)|$. For mass ratios in any fixed compact subset of $(0,\infty)^2$, a fourth-order match requires $J\ge c\delta$ on every circle, with one positive constant $c$ depending only on the compact set.

Let $M_0$ be the matrix obtained by putting all six derivatives equal to zero. The entries of $M-M_0$ are fixed linear forms in these derivatives, so $\|M-M_0\|\le C J$. At equal masses the restricted polynomials for $\sin(5t)$ and $\cos(5t)-1$ are linearly independent kernel vectors. Thus $\operatorname{rank} M_0\le6$ there, and every entry of $\operatorname{adj} M_0$ vanishes. These entries are polynomial in the masses, giving $\|\operatorname{adj} M_0\|\le C_K\delta$ on a fixed compact mass set. At $(1,1)$ the determinant has quadratic term $90000[A(u^2+v^2)-Duv]$ with $2A>|D|$. It follows that $\det M_0\ge c_K\delta^2$ near that point and then on the whole compact set by strict positivity away from it. Consequently $\|M_0^{-1}\|\le C'_K/\delta$ at unequal masses. Applying $M_0^{-1}(M_0-M)$ to a unit kernel vector of $M$ proves the bound. This argument controls the variation even along a sequence of splittings tending to zero.

The linear dependence is sharp for a single restricted circle for every sufficiently small prescribed mass splitting. Take $t_*=6\pi/5$ and solve
$$
 G(t)=1+p(\cos t-1)+q_1\sin t,\qquad
 p=\frac{(m_++m_-)/2-1}{\cos t_*-1},\qquad
 q_1=\frac{(m_+-m_-)/2}{\sin t_*}.
$$
Then $G(0)=1$, $G(\pm t_*)=m_\pm$, and $|p|+|q_1|=O(\delta)$, so $G>0$ for small $\delta$. Define
$$
 Y(t)=\sin(5t)\,G(t),\qquad b(t)=G(t)-H\prod_{s=0,\pm1}(1-\cos(t-t_s))^2.
$$
Both trigonometric polynomials have frequencies in $[-6,6]$. At the three lights $Y(t_s+t)/b(t_s+t)=\sin(5t)+O(t^5)$, with the same positive slope. The other seven zeros of $\sin(5t)$ are separated from the lights. The product is positive at each of them. A single sufficiently large $H$ makes $b$ negative at all seven throughout a small neighborhood of equal masses. The circle kernel is gapped by compactness and has exactly the three desired overlap zeros. The relative scalar three-jets there equal the three-jets of $G(t_s+t)/G(t)$, so $J\le C''\delta$. These frequency profiles lift individually to two-step torus words. Simultaneously realizing four independent velocity directions and matching the full transverse tensors on the entire torus remains open.
