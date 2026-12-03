# Sharp amplification of third-lag error in four-dimensional rotation orbits

Let $h_n$ and $h'_n$ be signed orbit overlaps from two rotations in $SO(4)$, each with its own unit starting vector. Assume $h_1=h'_1$ and $h_2=h'_2$. For every integer $n\ge3$ the smallest universal factor in the third-lag error bound is

$$
 |h_n-h'_n|\le C_n|h_3-h'_3|,\qquad C_n=\frac{n^2(n^2-1)(n^2-4)}{360}.
$$

For instance $C_3=1$ and $C_7=294$. The absolute projective readings also exhibit long-horizon instability. There are pairs whose first seven absolute readings differ by at most $O(n^{-6})$ while their absolute readings at lag $n$ differ by more than $1/4$ for all sufficiently large $n$.

## The optimal factor

The two rotation planes express each signed sequence as the Chebyshev moments of a probability measure on at most two plane cosines in $[-1,1]$. Every such measure is realized by a block rotation and a starting vector with the given squared projection weights. [Two-plane construction](projective-moment-bound.md)

The difference $L$ of the two measures, regarded as a linear functional on polynomials, is supported on at most four nodes. It annihilates $T_0,T_1,T_2$ by normalization and the two matching observations, hence every quadratic. With at most three distinct nodes, quadratic cardinal interpolation implies $L=0$. With four distinct nodes $x_0,\ldots,x_3$, cubic interpolation yields

$$
 L(T_n)=T_n[x_0,x_1,x_2,x_3]L(X^3)=\frac{T_n[x_0,x_1,x_2,x_3]}4L(T_3),
$$

since the divided difference is the leading coefficient of the interpolating cubic and $T_3(X)=4X^3-3X$. By Rolle's theorem the divided difference is $T_n'''(\xi)/6$ for some $\xi$ between the extreme nodes.

One has $\max_{[-1,1]}|T_n'''|=T_n'''(1)$. Indeed $T_j'=jU_{j-1}$, and the finite cosine sum for $U_{j-1}$ is a linear combination of Chebyshev polynomials with nonnegative coefficients. Repeated differentiation preserves this property, and each basis polynomial has absolute value at most its value $1$ at the right endpoint. The differential equation $(1-X^2)T_n''-XT_n'+n^2T_n=0$ gives $(2k+1)T_n^{(k+1)}(1)=(n^2-k^2)T_n^{(k)}(1)$. Taking $k=0,1,2$ gives $T_n'''(1)/24=C_n$.

To see that this factor is sharp, take nodes $1,1-\delta,1-2\delta,1-3\delta$ with $0<\delta\le2/3$. The first measure puts weights $1/4,3/4$ on the even-index nodes and the second puts $3/4,1/4$ on the odd-index nodes. Their difference is the alternating third difference divided by four. It annihilates quadratics and has $L(T_3)=6\delta^3$. As $\delta\downarrow0$ the divided difference of $T_n$ tends to $T_n'''(1)/6$. For every fixed $n$ this realizes ratios arbitrarily close to $C_n$.

## An instability visible after projection

For each integer $n\ge3$ use the two models above with $\delta_n=\pi^2/(2n^2)$. All four nodes belong to $[-1,1]$. Through lag seven their signed differences are bounded by $6C_7\delta_n^3=1764\delta_n^3$, and taking absolute values preserves that upper bound. At lag $n$, $n\arccos(1-j\delta_n)\to\pi\sqrt j$ for $j=0,1,2,3$. The respective signed overlaps therefore converge to

$$
 A=\frac{1+3\cos(\pi\sqrt2)}4,\qquad B=\frac{-3+\cos(\pi\sqrt3)}4.
$$

Since $4/3<\sqrt2<3/2$, the first cosine is strictly between $-1/2$ and $0$. This gives $|A|<1/4$ and $|B|\ge1/2$. In particular the limiting gap in absolute readings exceeds $1/4$. At lag 128 certified intervals give an absolute gap between 0.5329 and 0.5330. This family exhibits a sixth-power lower growth rate for the sensitivity of projective extrapolation to errors in the first seven readings. The optimal upper factor established above assumes the first two signed readings match exactly.

## Verification

The integer third-difference identities `Omega.OrbitDifference.moment_cancellation` and `Omega.OrbitDifference.cubic_separation` replay in a fresh strict kernel with 173 transitive declarations and zero axioms using Lean 4.35.0. They verify the algebra of the sharpness witness. The real interpolation and phase limit are derived above. The Python program verifies all 126 four-node subsets of a nine-point rational grid at horizons three through eighteen and evaluates the projected gap using certified real balls. [Integer proof](OmegaOrbitDifference.lean) · [Hosted replay driver](ReplayOrbitDifference.lean) · [Reproducible calculation](orbit-extrapolation.py) · [Library pin](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) · [Replay paths](arbitrary-starting-ray-counts.md)
