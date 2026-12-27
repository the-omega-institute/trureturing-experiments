# Five clearance exposures of the central chair with a shared ordinate

This note supports the paragraphs "Five clearance exposures (MODEL example)" in Section 30.9.3 of *Geometric Intuition for Quantum Computing*. The angle between the two waist routes, $\delta=2\arctan(19/180)$, is derived in [chair-yaw-moments.md](chair-yaw-moments.md).

## 1. The passing window

Put the origin at the centre of the big cube of the central chair, so this chair is $[-1,1]^3$ without its positive unit octant. Each of the seven outer chairs is moved outwards by $h=1/10$ along its three coordinate directions. A point $x$ is interior to the outer chair with the signs $\sigma\ne(+,+,+)$ if and only if $h<\sigma_ix_i<2+h$ for all $i$ and $\sigma_ix_i>1+h$ for some $i$. The central chair is turned about $(1,1,1)$ by $\alpha$ and then tested. Contact is allowed.

The central chair is invariant under the turn by $120^\circ$, and the exchange of two coordinates turns $\alpha$ into $-\alpha$ and permutes the outer chairs. So we may fold $\alpha$ to $[0,\pi/3]$.

**Claim 1.** The turned chair passes if and only if $f(\alpha)=\frac23(\cos\alpha-1)+\frac2{\sqrt3}\sin\alpha\le h$. On $[0,\pi/3]$ this means $3\alpha\le r$ with

$$
r=6\arctan\frac{\sqrt3\,(40-\sqrt{1428})}{86}.
$$

*Proof.* The rotation has the rows $(a,c,b),(b,a,c),(c,b,a)$ with $a=\frac13(1+2\cos\alpha)$ and $b,c=\frac13(1-\cos\alpha)\pm\frac1{\sqrt3}\sin\alpha$. On $[0,\pi/3]$, $a\in[\frac23,1]$, $b\ge0\ge c\ge-\frac13$ and $a+b+c=1$. So every coordinate of the turned big cube is at most $a+b-c=1-2c=1+f(\alpha)$ in absolute value. If $f(\alpha)\le h$, no point has a coordinate beyond $1+h$, and there is no overlap.

Let $f(\alpha)>h$. The corner $(1,-1,1)$ of the chair moves to $(1-2c,\,1-2a,\,1-2b)$. The first coordinate is above $1+h$, the second is at most $-\frac13<-h$. If $\lvert1-2b\rvert>h$, points of the open chair near the corner land in an open outer chair, because the second coordinate is negative and all coordinates are below 2 in absolute value. If $\lvert1-2b\rvert\le h$, use the boundary point $(1,-1,\frac12)$. We have $b+2c=(1-\cos\alpha)-\frac1{\sqrt3}\sin\alpha\le0$ because $\tan\frac\alpha2\le\frac1{\sqrt3}$. So the first image coordinate is $1-2c-\frac b2\ge1+\frac b2\ge1.225$. The second is $b-a+\frac c2\le0.55-\frac23<-h$. The third is $c-b+\frac a2=\frac12-\frac32b+\frac c2\le-0.175<-h$. Again nearby points of the open chair land in an open outer chair.

On $[0,\pi/3)$ the derivative of $f$ is positive, because $\tan\alpha<\sqrt3$. With $u=\tan(\alpha/2)/\sqrt3$ one gets $f=4u(1-u)/(1+3u^2)$. The equation $f=\frac1{10}$ becomes $43u^2-40u+1=0$. Its smaller root is $(40-\sqrt{1428})/86$. $\square$

In terms of the tripled angle the chair passes if and only if $\lvert3\alpha\rvert_{2\pi}\le r$. Here $\lvert\cdot\rvert_{2\pi}$ is the distance to $2\pi\mathbb Z$. Numerically $r=0.267016\ldots$

## 2. The record

Put $x=3\gamma\log2$ and $s=\pi/3$. Let $y$ be three times the sum of the terminal turn and the mounting offset of a route. The bit $A$ is 1 if $\lvert x+y\rvert_{2\pi}\le r$. The label is $J=j$ if $\lvert2x+y+c_j\rvert_{2\pi}\le r$ with $(c_1,\dots,c_4)=(0,s,3s,4s)$, and $J=0$ if there is no such $j$. Since $2r<s$, at most one label passes. In this section $x$ is uniform on the circle.

**The joint law.** On $A=1$ write $x=-y+u$, $\lvert u\rvert\le r$. Then $2x+y+c_j=2u-(y-c_j)$. The set of $2u\in[-2r,2r]$ within $r$ of $y-c_j$ has the length $p(y-c_j)$ with

$$
p(v)=\min\bigl(2r,\,[3r-\lvert v\rvert_{2\pi}]_+\bigr).
$$

Hence $\Pr(A=1,J=j)=p(y-c_j)/(4\pi)$ for $j\ge1$. The marginals are $\Pr(A=1)=\Pr(J=j)=r/\pi$ and do not depend on $y$. So the law is determined by the four numbers $p(y-c_j)$.

**Two routes.** Let the values of $y$ be $z\pm K$. With $D_j=p(z+K-c_j)-p(z-K-c_j)$, the entries $(1,j)$ and $(0,j)$ differ by $\pm D_j/(4\pi)$, and the entries $(1,0)$ and $(0,0)$ by $\mp\sum_jD_j/(4\pi)$. The total variation distance is

$$
\frac1{4\pi}\Bigl(\sum_j\lvert D_j\rvert+\Bigl\lvert\sum_jD_j\Bigr\rvert\Bigr)=\frac1{2\pi}\max\Bigl(\sum_j[D_j]_+,\sum_j[-D_j]_+\Bigr).
$$

If the mounting offsets differ by at most $d$, then $K$ ranges over $[k-\frac32d,k+\frac32d]$ with $k=\frac32\delta$.

**Lemma.** Put $K_*=\frac s2-r$, $t=3r+K-s$ and $a_0=[r-K]_+$. For $K_*\le K\le2k-K_*$ the minimum over $z$ of the total variation distance is $[t-a_0]_+/(2\pi)$.

*Proof.* The program checks $0<s-3r<K_*<r<k$ and, on the whole range, $K<\frac s2$, $3s>8r$, $0<t<2K$, $t<2r$ and $t<\frac s2$. Let $v>0$ be the distance from $z$ back to a label $c_j$. As $p$ is even and decreasing in the distance, $D_j\le0$, with $\lvert D_j\rvert=b(v)=p(v-K)-p(v+K)$. For a label ahead of $z$, $D_j=b(v)$. The computation is about distances below $\pi$; the largest distance used is $s+t+K<\pi$, and labels farther away than $3r+K$ do not contribute.

The values of $b$ are

$$
b(v)=[\min(v+K-r,2v,2K)]_+\ \text{ if }v+K\le3r,\qquad b(v)=\min(2r,[3r-\lvert v-K\rvert]_+)\ \text{ if }v+K\ge3r .
$$

(i) $b(v)\ge t$ for $\frac s2\le v\le s$. In the second case $b(v)=\min(2r,3r+K-v)\ge\min(2r,t)=t$. In the first case $b(v)\ge\min(\frac s2+K-r,2K)$, and $\frac s2+K-r>t$ because $3s>8r$.

(ii) If $z$ lies between two labels at distance $s$ from each other, one of them has distance between $\frac s2$ and $s$. By (i) the maximum in the distance formula is at least $t$.

(iii) Let $z$ lie between two neighbouring labels at distance $2s$. By reflection let the nearer label be behind $z$, at distance $v\le s$. If $v\ge\frac s2$, use (i). If $v<\frac s2$, the label behind it has distance $s+v$ and the same sign, with $b(s+v)=[3r+K-s-v]_+=[t-v]_+$. We show $b(v)+[t-v]_+\ge t-a_0$. If $v+K\ge3r$, then $v-K<\frac s2-K<r$, so $b(v)=2r>t$. Let $v+K<3r$. For $v\ge t$, $b(v)\ge\min(t+K-r,2t,2K)\ge t-a_0$. For $v<t$, one of the following holds: $b(v)=v+K-r$ and the sum is $t+K-r\ge t-a_0$; or $b(v)=2v$ and the sum is above $t$; or $b(v)=2K$ and the sum is $2K+t-v>t$; or $b(v)=0$ with $v\le r-K$ and the sum is at least $t-(r-K)$.

So the minimum is at least $[t-a_0]_+$. At $v=a_0$ in a gap of length $2s$, $b(a_0)=0$, the second label gives $t-a_0$, and the labels ahead are farther away than $3r+K$. The bound is attained. $\square$

**Offset 0.02.** The value of the lemma, $\min(3r+K-s,2r+2K-s)$, increases with $K$. For $d=0.02$ the smallest $K$ is $k-0.03>r$, so the minimum over all mountings is

$$
\frac{3r+k-0.03-s}{2\pi}=0.006262615\ldots
$$

**First collision.** The minimum in the lemma is positive for $K>K_*$ and zero for $K=K_*$. So the first offset difference for which the two joint laws can agree is

$$
d_*=\tfrac23(k-K_*)=\delta-\tfrac23\Bigl(\frac s2-r\Bigr)=0.039277141\ldots
$$

At $d_*$ take $y=s-3r$ and $y=-r$, which differ by $2K_*$. In both cases $p(y-c_1)=2r$. The other three values are 0, because the distances of $y$ to $s,3s,4s$ are at least $3r$. The two joint laws are equal.

**Paired inputs.** If both routes use the same $x$, the arcs $A=1$ have centres $2K_*<2r$ apart. Their symmetric difference has length $4K_*$, a fraction $2K_*/\pi=0.16334\ldots$ of the circle, about $16.33$ percent. All five bits agree for almost every $x$ only if the arcs $A=1$ coincide, that is, if the two values of $y$ are equal. This requires an offset difference of $\delta$.

## 3. Actual ordinates

For ordinates in $(0,T]$ the phases $x$ have discrepancy $O(1/\log T)$. The section gives the computation. It uses the classical Riemann hypothesis, the sharp cutoff formula at $X=8^m$ and the inequality of Erdős and Turán, in the same way as section 7 of [strip-total-count-fit.md](strip-total-count-fit.md). Every event of a record is a union of a bounded number of intervals of $x$. The number does not depend on the mounting. So the same error bound holds for all probabilities above and for the minimal distance.

## 4. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair-clearance-exposures.py` tests Claim 1 with exact rational rotations, encloses all constants with rational arithmetic, and compares the minimum with a grid of 15600 pairs of mountings (floating point).

First posted as a discussion comment on the book repository.
