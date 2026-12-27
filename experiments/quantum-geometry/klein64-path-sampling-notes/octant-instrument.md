# A finite instrument for the octant direction measurement

Supports one passage of section 39.11.1 of *Geometric Intuition for Quantum Computing*: "if a measurement in the positive octant $O$ returns $v$ and prepares a qubit along it, four freely chosen directions suffice and are necessary to give the same output; with a sufficiently fine table of prescribed directions at most nine entries suffice; keeping the continuous measurement and preparing a finite table entry $z$ instead lowers the Bell pass rate by $\tfrac12\mathbb E[\sin^2(\angle(v,z)/2)]>0$".

## 1. The channel and its moments

Let $\lambda$ be normalized spherical area on $O$ and $P_v=(I+v\cdot\sigma)/2$. The success branch is $\Phi_O(\rho)=\tfrac14\int_O\operatorname{tr}(P_v\rho)P_v\,d\lambda(v)$. A finite instrument uses effects $w_iP_{v_i}/4$, prepares $P_{v_i}$, and adds the failure effect of the original octant measurement.

Expanding both factors $P_v$ in the Pauli basis shows that $\Phi_O$ is a linear function of the mass, the first moments $\mathbb E[v_i]$ and the second moments $\mathbb E[v_iv_j]$ of $\lambda$. Conversely the outputs on $I$ and the three Pauli matrices recover these moments. So a positive measure with the same moments gives the same linear map, and then also the same map tensored with the identity on any reference system.

With the height $z=v_3$ uniform on $[0,1]$ (Archimedes) and the azimuth $\varphi$ uniform on $[0,\pi/2]$, permutation symmetry gives
$$
\mathbb E[v_i]=\tfrac12,\qquad\mathbb E[v_i^2]=\tfrac13,\qquad\mathbb E[v_iv_j]=\mathbb E[1-z^2]\,\mathbb E[\cos\varphi\sin\varphi]=\tfrac23\cdot\tfrac1\pi=\frac{2}{3\pi}\quad(i\ne j).
$$

## 2. Four nodes are necessary

Let $u(v)=(1,v)^{\mathsf T}$ and $M=\mathbb E_\lambda[uu^{\mathsf T}]$. A nonzero affine function cannot vanish on an open patch of the sphere, so $M$ is positive definite. A rule $\sum_iw_i\delta_{v_i}$ with the same moments has $\sum_iw_iu(v_i)u(v_i)^{\mathsf T}=M$, a sum of rank-one terms, so it needs at least four nodes.

## 3. Four freely chosen nodes suffice

The sum $s=v_1+v_2+v_3$ has mean $m=3/2$ and second moment $1+6\cdot\frac2{3\pi}=1+4/\pi$. Put $s_+=\sqrt3$ and
$$
s_-=m-\frac{1+4/\pi-m^2}{s_+-m},\qquad a=\frac{s_-+\sqrt{2(3-s_-^2)}}3,\qquad b=\frac{s_--a}{2}.
$$
From $3<\pi<16/5$ we get $0<1+4/\pi-m^2<1/12$, and from $\sqrt3>5/3$ we get $s_+-m>1/6$. So $1<s_-<m$. Then $(a,b,b)$ is a unit vector with coordinate sum $s_-$, and $b>0$ because $s_-^2>1$. Take the node $v_+=(1,1,1)/\sqrt3$ with weight $w_0=(m-s_-)/(s_+-s_-)$ and the three permutations of $(a,b,b)$ with weight $(1-w_0)/3$ each. This two-point law of $s$ has mean $m$ and second moment $1+4/\pi$. Permutation symmetry and unit length then give $\mathbb E[v_i]=m/3$, $\mathbb E[v_i^2]=1/3$ and $\mathbb E[v_iv_j]=(\mathbb E[s^2]-1)/6$, the area moments. Numerically $a\approx0.94745343$, $b\approx0.22619903$ and $w_0\approx0.30147117$; all nodes lie in the open octant.

## 4. At most nine entries from a fine table

Map $v$ to the moment point $\mu(v)=(v,vv^{\mathsf T})\in\mathbb R^3\times\operatorname{Sym}_3$. An affine function of $\mu$ that is constant on the open octant is constant on the sphere, by analyticity. Comparing antipodal points removes its linear part, and the quadratic part must be a multiple of $\operatorname{tr}(vv^{\mathsf T})$. So the affine hull of the moment points is the eight-dimensional hyperplane $\operatorname{tr}(vv^{\mathsf T})=1$.

The area moment point $\bar\mu=\mathbb E_\lambda\mu$ lies in the relative interior of the convex hull. Otherwise a supporting hyperplane gives an affine function of $\mu$ that is nonnegative on all moment points and has integral zero, hence vanishes on the open octant and is constant, which is impossible. So a ball of some radius $r$ around $\bar\mu$ in the hyperplane lies in the hull. A sufficiently fine table approximates the support function of the hull within $r/2$ uniformly over unit directions, so its own hull still contains $\bar\mu$. By Carathéodory's theorem in eight dimensions, nine table entries with positive weights suffice; repeated entries are merged.

## 5. The Bell test

Feed one half of $\lvert\Phi\rangle=(\lvert00\rangle+\lvert11\rangle)/\sqrt2$. The marginal is $I/2$, so the octant occurs with probability $1/8$ and the conditional direction has law $\lambda$. Given $v$, the reference is left in $P_v^{\mathsf T}$. Preparing $P_z$ instead of $P_v$, the Bell projection passes with probability $\langle\Phi\rvert P_z\otimes P_v^{\mathsf T}\lvert\Phi\rangle=\tfrac12\operatorname{tr}(P_zP_v)=\tfrac14(1+v\cdot z)$, against $\tfrac12$ for $z=v$. The loss is $\tfrac14(1-v\cdot z)=\tfrac12\sin^2(\angle(v,z)/2)$. A finite table has area zero, so the expected loss is strictly positive even when $z$ is chosen at random given $v$.

## 6. What the program checks

`octant-instrument.py` (python-flint 0.9.0) integrates the octant moments with Arb, checks the rational bounds for $s_-$, the unit vector $(a,b,b)$, the calibration values and all moments of the four-node rule, the leading minors of $M$, the affine dimension of the moment points of 25 rational octant directions, and the Bell loss formula on an example. It prints `PASS 10 checks`.

First posted as a discussion comment on the book repository.
