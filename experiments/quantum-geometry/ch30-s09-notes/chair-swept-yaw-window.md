# The safe starting yaws of the central chair between withdrawn outer chairs

This note supports the paragraphs "Sweep inside the plain outer seats (MODEL)" in Section 30.9.3 of *Geometric Intuition for Quantum Computing*.

## 1. Setting

The central chair is $[-1,1]^3$ without its positive unit octant. The outer chair with the signs $\sigma\ne(+,+,+)$ is moved outwards by $d$ in each coordinate. A point $x$ is interior to it if and only if

$$
d<\sigma_ix_i<2+d\ (i=1,2,3)\quad\text{and}\quad\sigma_ix_i>1+d\text{ for some }i. \tag{1}
$$

The withdrawal $d\in[\frac{31}{256},\frac{33}{256}]$ is fixed during a sweep. Contact is allowed; an overlap of interiors is a collision.

The motion at each instant consists of a yaw about the vertical third axis, then a tilt by at most $\beta_0=2\arctan\frac1{1024}$ about any horizontal axis through the origin, then a translation by at most $\tau=\frac1{512}$ in each coordinate. The actual yaw is continuous and differs from the nominal one by at most $\varepsilon=\frac1{32}$. The nominal yaw runs from the start $b$ to $b+\theta_i$ with $\theta_1=2\arctan\frac{144}{745}$ for the one-turn route and $\theta_2=2\arctan\frac{65}{756}$ for the two-turn route.

Let $a\in[0,\frac\pi4]$ be the distance from the actual yaw to $\frac\pi2\mathbb Z$, and put $A=\cos a+\sin a$, $D=\cos a-\sin a$. Tilt and translation move each coordinate by less than $E=\frac3{512}$, because $2\sqrt3\sin(\beta_0/2)+\tau<E$.

## 2. The largest horizontal extent

Put $k=1-\cos\beta_0$, $S=\sin\beta_0$ and

$$
F(a)=\max_{0\le u\le1}\bigl[A(1-ku^2)+kDu\sqrt{1-u^2}+Su\bigr].
$$

**Lemma 1.** For $\frac1{16}\le a\le\frac16$ the largest absolute value of a horizontal coordinate over all points of the chair and all allowed tilts and translations is $\tau+F(a)$. It is attained at a lower corner.

*Proof.* Let the point be $(x,y,z)$ after the yaw. A tilt by $\beta$ about the axis $(n_1,n_2,0)$ gives the first coordinate

$$
x\bigl(1-(1-\cos\beta)n_2^2\bigr)+(1-\cos\beta)n_1n_2y+n_2z\sin\beta .
$$

Put $u=\lvert n_2\rvert$, $v=\lvert n_1\rvert$. The yawed square has the vertices $\pm(A,-D)$ and $\pm(D,A)$, or their mirror images in the first axis if the yaw is below the multiple of $\frac\pi2$. The coefficient of $y$ is at most $1-\cos\beta\le k$ in absolute value, and $\tan a>k/(1-k)$. So the maximum over the square is at $(A,\mp D)$, with the sign of $n_1n_2$ chosen favourably. The best vertical term is $u\sin\beta$. It is attained at $z=-1$ for one sign of $n_2$. The value is $A(1-(1-\cos\beta)u^2)+(1-\cos\beta)Duv+u\sin\beta$. Its derivative in $\beta$ is at least $u(\cos\beta-A\sin\beta)\ge0$, so $\beta=\beta_0$ is best. The translation adds $\tau$. The corner lies in the slab $-1\le z\le0$, where the chair contains the full square. The other horizontal directions are equivalent, because the square and the set of tilts are invariant under quarter turns. $\square$

For fixed $u$ the derivative of the bracket in $a$ is $(1-ku^2)D-kAuv>0$. So $F$ is strictly increasing on $[\frac1{16},\frac16]$. Let $a_*$ be the solution of

$$
\tau+F(a_*)=1+\tfrac{31}{256}.
$$

**Lemma 2.** (i) If $a\le a_*$, no allowed tilt, translation and withdrawal gives a collision. (ii) If $a_*<a\le\frac16$, some allowed tilt and translation gives a collision for $d=\frac{31}{256}$. (iii) If $\frac3{20}\le a\le\frac\pi4$, every allowed tilt, translation and withdrawal gives a collision.

*Proof.* (i) Vertical coordinates are at most $1+E<1+d$ in absolute value. For $a\ge\frac1{16}$ the horizontal ones are at most $\tau+F(a)\le1+\frac{31}{256}\le1+d$. For $a<\frac1{16}$ they are at most $A+E\le1+a+E<1+d$. So (1) fails for every point.

(ii) Take the extremal corner and motion of Lemma 1. One horizontal coordinate exceeds $1+d$ in absolute value. The other one is at least $D-E>d$, and the vertical one is at most $-(1-E)<-d$. All are below 2 in absolute value. Points of the open chair near the corner satisfy (1) for an octant below the horizontal plane. This octant is not $(+,+,+)$.

(iii) Put $d'=\frac{33}{256}+E$. It suffices to find a point of the open yawed square with one coordinate above $1+d'$ and the other below $-d'$ or above $d'$. Then the point at the height $z=-\frac34$ belongs to the open chair, and after any displacement below $E$ it satisfies (1) for a lower octant. By symmetry let the vertex be $(A,-D)$. The function $A$ increases on $[0,\frac\pi4]$ and exceeds $1+d'$ at $a=\frac3{20}$. If $D>d'$, take a point near the vertex. If $D\le d'$, follow the edge from $(A,-D)$ to $(-D,-A)$. It meets the height $-d'$ at the first coordinate $(1-d'\cos a)/\sin a$. This decreases in $a$, because its derivative has the sign of $d'-\cos a$, and at $\frac\pi4$ it equals $\sqrt2-d'$. This is above $1+d'$ since $(1+2d')^2<2$. A point of the open square slightly below this one will do. $\square$

The program encloses $a_*$. Writing $v=\sqrt{1-u^2}$, the bracket becomes a function of $v$ with second derivative at most $2kA-S<0$. So its value at one point $v_0$ and the slope there bound the maximum from both sides. The result is $0.125365761<a_*<0.125365762$.

## 3. The sweeps

**Two-turn route.** The possible actual yaws are exactly the points of $[b-\varepsilon,b+\theta_2+\varepsilon]$; each of them is reached with a constant yaw error. By Lemma 2 the sweep passes for all allowed errors and withdrawals if and only if this interval lies in one of the intervals $[\frac{m\pi}2-a_*,\frac{m\pi}2+a_*]$. (These are disjoint, and between them there are yaws with a collision.) So the guaranteed starting yaws are

$$
b\in\bigl[-a_*+\tfrac1{32},\,a_*-\theta_2-\tfrac1{32}\bigr]\quad\text{modulo }\tfrac\pi2 .
$$

The length is $2a_*-\theta_2-\frac1{16}=0.01669570504\ldots$, and the midpoint is $-\theta_2/2$.

**One-turn route.** A collision-free continuous yaw stays in one interval of length $\frac3{10}$ around a multiple of $\frac\pi2$, by Lemma 2 (iii). The actual yaw changes by at least $\theta_1-2\varepsilon>\frac3{10}$. So the one-turn sweep collides from every starting yaw, for every allowed error.

## 4. An oblique collision

Take $d=\frac{31}{256}$, the yaw $2\arctan(0.0627651066)$, the translation $(\frac1{512},0,0)$ and the full tilt $\beta_0$. For the tilt axes $(\pm1,0,0)$ and $(0,\pm1,0)$ all coordinates stay below $1+d$, so the chair passes. For the axis

$$
\frac{(4720,-5569599,0)}{5569601}
$$

the point $(1-10^{-11},-1+10^{-11},-1+10^{-11})$ of the open central chair lands in the open outer chair with the signs $(+,-,-)$. The yaw exceeds $a_*$ by less than $3\cdot10^{-10}$. So testing the four coordinate tilts alone does not give the threshold.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair-swept-yaw-window.py` uses exact rational rotations and rational enclosures of the arctangents.

First posted as a discussion comment on the book repository.
