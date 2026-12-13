# Which triple-orthogonality probabilities can rational starting rays attain?

Let $V=\{-1,1\}^3$, and let $O$ be the rotation induced by conjugation with a real projective quaternion ray. Write $N(O)$ for the number of ordered pairs $(v,m)\in V^2$ satisfying $(Ov)\cdot m=-1$. In the depth-two model with independent Haar phases on the six gates, the same bilateral word is applied twice. The probability of three pairwise orthogonal rays is $N(O)/256$. The real maximum is 24 incidences, attained by the 24 rotations of the cube. [Gate law and count](arbitrary-starting-ray-counts.md)

Among all other real rotations the maximum is **18**. Among rational projective quaternion rays the complete list of counts is **0, 2, 4, 12, 24**, so the largest probability below $3/32$ is $3/64$ on this domain. Rationality here means the ray admits a nonzero rational representative. Its normalization can involve a square root.

## Common body diagonals and the sharp real bound

For fixed $y=Ov$ call each $m$ with $y\cdot m=-1$ a hit. If $y$ is a cube vertex there are three hits. Otherwise there are at most two, as shown in the gate count above. A rotation sending two distinct body-diagonal lines to body-diagonal lines is a cube rotation. To see this, orient their source and image vertices using $O$ so the two ordered pairs have the same dot product, either $1$ or $-1$. The cube rotations act transitively on the eight vertices. The rotations of order three fixing one vertex cycle its three neighbors of either fixed dot product. Thus one cube rotation realizes the prescribed images of both vertices. A proper rotation is determined by its values on two independent vectors.

Consequently any rotation outside the cube group has at most two rows with three hits. The six remaining rows have at most two each, giving $N(O)\le18$. Put $a=(1,1,1)$, $b=(-1,1,1)$ and $c=(0,(1+\sqrt5)/2,(1-\sqrt5)/2)$. Define $O=[a,c,a\times c][a,b,a\times b]^{-1}$ with the vectors as columns. Since $|b|^2=|c|^2=3$ and $a\cdot b=a\cdot c=1$, the two bases have equal Gram matrices and positive determinants. Hence $O$ is a rotation. In lexicographic order on $V$ its eight row counts are $(3,2,2,2,2,2,2,3)$.

## Rational rotations

If a nonvertex row has two hits, those vertices can only differ in one coordinate. A difference in two coordinates forces $y$ to be a vertex by the norm argument in the gate count, while antipodal vertices cannot both have dot product $-1$. The differing coordinate of $y$ must vanish. The other signed coordinates $s,t$ then satisfy $s+t=-1$ and $s^2+t^2=3$, giving $st=-1$ and $s,t=(-1\pm\sqrt5)/2$. A rational rotation therefore has at most one hit on each nonvertex row. The same holds for columns by using $O^\mathsf{T}$.

If exactly one body diagonal is shared, the two corresponding rows contribute six. Every other row has a hit because its source vertex has dot product $1$ or $-1$ with a vertex on the shared diagonal. Choose the sign of the corresponding image vertex to give dot product $-1$. The total is 12.

Suppose there is no shared diagonal. Represent the four unoriented body diagonals by the tetrahedral vertices $v_1=(1,1,1),v_2=(1,-1,-1),v_3=(-1,1,-1),v_4=(-1,-1,1)$. Every line pair with $|(Ov_i)\cdot v_j|=1$ gives two hits, and every row and column of this four-by-four array contains at most one qualifying pair. If three pairs occur, relabel their source and target independently by cube rotations to put them in the first three diagonal positions. All permutations of the four body diagonals are available, because the 24 cube rotations act faithfully on these lines. Indeed, a rotation acting trivially sends each $v_i$ to $\pm v_i$. Their pairwise nonzero products force a common sign, and determinant one forces that sign to be positive. The relabeling preserves rationality because the cube rotations have signed permutation matrices.

Write the resulting rotation using a nonzero rational projective quaternion $(w,x,y,z)$, with $u=(x,y,z)$ and $D=w^2+u\cdot u$. Every rational rotation has such a quaternion. For $\operatorname{tr}(O)\ne-1$ the usual quaternion rotation formula gives a representative with scalar coordinate $1+\operatorname{tr}(O)$ and vector coordinates $(O_{32}-O_{23},O_{13}-O_{31},O_{21}-O_{12})$ for the convention $v\mapsto qv\bar q/D$. For trace $-1$ use a rational vector spanning the axis $\ker(O-I)$ and scalar coordinate zero. The inverse quaternion convention gives the same diagonal products.

For $i=1,2,3$ put $B_i=3(w^2-u\cdot u)+2(u\cdot v_i)^2$. The three incidence assumptions give $B_i=e_iD$ with $e_i\in\{-1,1\}$. If all signs agree, the first three $u\cdot v_i$ have a common absolute value. If the value is zero then $u=0$. Otherwise write their values as $\pm A$. Since $\sum v_i=0$ and $\sum v_i v_i^\mathsf{T}=4I$, three equal signed values make $u$ parallel to $v_4$. A mixture gives two $+A$ and two $-A$ across all four vertices and makes $u$ parallel to a coordinate axis. In the body-diagonal case the axis is shared. For a coordinate-axis rotation of angle $\theta$, each diagonal product is $1+2\cos\theta$. Equating it to $\pm1$ forces a quarter turn or a half turn, both cube rotations.

For mixed signs, simultaneously permute the three chosen line pairs so that $e_1=e_2=e=-e_3$, using conjugation by a cube rotation. The equal products give $B_1-B_2=8x(y+z)=0$. If $x=0$, the equations $B_1+B_3=0$ and $B_1-B_3=2eD$ give $y^2+z^2=3w^2$ and $yz=ew^2$. Thus $(y\pm z)^2=(3\pm2e)w^2$. Here $w\ne0$, and one right-hand side is $5w^2$, impossible over the rationals. If $y=-z=t$, the sum gives $3w^2=x^2+2t^2+4xt$. The difference gives $e(x^2+xt+2t^2)=3t(x-t)$. For $e=1$ this implies $(x-t)^2+4t^2=0$, forcing the zero quaternion. For $e=-1$ it gives $(x+2t)^2=5t^2$, again impossible for a nonzero rational quaternion. This excludes three matched pairs and leaves $N(O)\in\{0,2,4\}$ when no diagonal is shared.

The rational representatives $(0,0,1,-5),(0,1,-4,-1),(0,1,-4,-2),(0,1,-5,-4),(0,0,0,1)$ give $0,2,4,12,24$ respectively. The replay verifies the counts, the 24 relabelings, the quadratic identities for the two branches and the real 18-hit example by exact arithmetic. Run `uv run --script cube-incidence-spectrum.py` from this directory. [Exact replay](cube-incidence-spectrum.py)

## The complete real spectrum

For arbitrary real projective starting rays the possible values of $N$ are exactly $0,2,4,6,12,18,24$. Thus the two probabilities attained on the real domain beyond the rational list are $3/128$ and $9/128$.

First consider a nonvertex row with two hits. The preceding coordinate calculation makes its image a signed permutation of $c=(0,(1+\sqrt5)/2,(1-\sqrt5)/2)$. Cube rotations act transitively on these 24 vectors. One may freely choose the sign of the zero coordinate's axis to make the permutation proper. By multiplying $O$ on the left and right by cube rotations, arrange $Ob=c$ for the vertex $b=(-1,1,1)$. A nonvertex column with two hits gives the same problem for $O^\mathsf{T}$, which has the same count.

Use the explicit rotation $O_0$ above sending $b$ to $c$. Every rotation in this family equals $O_0 A(t)$, where $A(t)$ fixes $b$. Rotation by the projective quaternion $(1,t b)$ gives the full circle with the half turn at $t=\infty$. With $[b]_\times v=b\times v$ one has
$$
(1+3t^2)A(t)=(1-3t^2)I+2t^2bb^\mathsf T+2t[b]_\times.
$$
For each $(v,m)\in V^2$, form $p_{v,m}(t)=(1+3t^2)((O_0 A(t)v)\cdot m+1)$. These are polynomials of degree at most two over $\mathbb Q(\sqrt5)$. Exactly four vanish identically. At infinity the coefficient of $t^2$ determines the hit, giving four. For finite $t$, write $r=\sqrt5$. The nonzero polynomials have real roots only in the two rows of the table. The third column counts distinct equations vanishing in addition to the four permanent hits.

| $N$ | Values of $t$ | Additional equations |
|---|---|---|
| 6 | $-2-r,-r,2-r,(4+r)/11,(r-4)/11,r/5$ | 2 each |
| 18 | $0,-1,1,-r/5,r-2,r+2$ | 14 each |

The exact replay factors all 64 polynomials over the specified real embedding of the quadratic field, skips irreducible quadratics only when their discriminant is strictly negative, and counts each equation once at each root. In particular $t=-\sqrt5$ realizes six hits.

It remains to consider arrays in which every nonvertex row and column has at most one hit. With shared diagonals the earlier argument gives 12 or 24. Without a shared diagonal three matched line pairs satisfy the same diagonal equations as in the rational proof. Equal signs force a shared diagonal over the reals as well. For mixed signs the branch $x=0$ can be normalized to $w=1$. For each $e=\pm1$ the four choices $y+z=\pm\sqrt{3+2e}$ and $y-z=\pm\sqrt{3-2e}$ exhaust this branch. The other branch has $y=-z=t\ne0$ and $e=-1$. Normalize to $t=1$. Then $x=-2\pm\sqrt5$ and $w=\pm1$. All twelve listed quaternions have 18 hits, including a pair of three-hit rows. The replay checks the 64 dot products of each. Thus in the absence of both a shared diagonal and any nonvertex two-hit row or column there are at most two matched line pairs. The rational examples already realize all three possibilities in this case. [Polynomial and quaternion replay](cube-incidence-spectrum.py)
