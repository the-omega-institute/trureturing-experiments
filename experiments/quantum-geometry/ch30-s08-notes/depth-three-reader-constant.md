# The sharp inverse constant of the four throat readings at depth three

This note supports the paragraph "The worst instrument error also depends on where the two lines fall relative to the detectors" in section 30.8.3 of *Geometric Intuition for Quantum Computing*. It proves that the constant $C_*$ of that paragraph has one normalized optimum, characterizes it algebraically and encloses it in an interval of length $2\cdot10^{-14}$. The proof is written by hand and uses a finite rational computation. It is not a Lean verification.

## Definitions

A line in the common plane is given by its doubled angle $\tau$. Two lines whose doubled angles differ by $2h$, $0 < h\le\pi/2$, have chord distance $2\sin h$. The reader records

$$
G(\tau)=(P_+(\tau),P_-(\tau),P_+(\tau+\beta),P_-(\tau+\beta)),\qquad P_\pm(\tau)=\frac{15\lvert\sin\tau\rvert}{34\pm16\cos\tau},
$$

with $\cos\beta=-7/25$, $\sin\beta=-24/25$. The two pairs of readings are called the two *settings*.

Let $B$ be a $3\times2$ matrix formed by two columns of a depth-three cell. It sends local lines to physical lines. The local chord distance $d$ is measured before $B$ is applied, the readings after it, and the detector may be turned freely in the physical plane. $C_*$ is the least number with $d\le C_*\lVert\Delta G\rVert_\infty$ for all depth-three column pairs, all pairs of lines and all detector angles. The largest condition number of a depth-three column pair satisfies $K+1/K=18$, so $K=9+4\sqrt5$ (see [the depth note](nested-cell-distortion-by-depth.md)).

## Local distance against physical distance

Up to scale the inverse map has singular values $1,k$, where $k=\kappa(B)$. For physical unit lines at doubled angles $\mu\pm h$ from its weakest direction, the squared lengths of the images are $a-b\cos(\mu\pm h)$ with $a=(k^2+1)/2$, $b=(k^2-1)/2$. The local chord is the physical chord times $k$ divided by the product of the two lengths. With $x=\cos h$, $s=\sin h$, $c=\cos\mu$ the squared product is $a^2-2abcx+b^2(c^2-s^2)$. Put $t=\tan(h/2)$. If $kt\le1$, then $b\le ax$, so this quadratic decreases on $c\le1$ and its least value is $(a-bx)^2=\bigl((1+k^2t^2)/(1+t^2)\bigr)^2$. Hence

$$
\frac{d}{2\sin h}\le M(k,t)=\frac{k(1+t^2)}{1+k^2t^2}\qquad(kt\le1),
$$

with equality when the bisector of the two physical lines is the weakest direction of the inverse map, that is, the direction of greatest stretch of $B$. $M$ increases in $k$ for $kt\le1$. In all cases $d\le2$.

## Difference of the readings

Fix a setting and let $m$ be the angle of its midpoint, so the endpoints are $m\pm h$. Write $q=\lvert\cos m\rvert$ and let $y$ be the sine of the distance from $m$ to the nearest zero of the sine. Divide the change of a reading by the chord $2s$.

*Both endpoints on one side of a zero.* The label whose denominator is the larger one at the midpoint gives

$$
g(q,x)=\frac{15(34q+16x)}{900+256(q^2+x^2)+1088qx}.
$$

This follows from $\sin(m+h)-\sin(m-h)=2s\cos m$, $\sin(m+h)\cos(m-h)-\sin(m-h)\cos(m+h)=2sx$ and $(34+16qx)^2-256y^2s^2=900+1088qx+256(q^2+x^2)$. The numerator of $\partial g/\partial q$ is a positive multiple of $30600-8704x^2-8704q^2-8192qx\ge5000$, so $g$ increases in $q$. At $q=0$ the function $g(0,x)=240x/(900+256x^2)$ increases in $x$ on $[0,1]$.

*A zero of the sine between the endpoints.* Now $m$ has distance at most $h$ from the zero. With $c=\cos$ of that distance one label gives

$$
A=\frac ys\cdot\frac{15(34x-16c)}{(34-16cx)^2-256y^2s^2}
$$

and the other gives the same expression with $+16$ in place of $-16$.

## Branches that need no search

Let $\rho=d/\lVert\Delta G\rVert_\infty$ for one configuration. Each bound below is under $69.41513230$, which is under the lower bound for $C_*$ found later.

1. $s\ge3/5$. The sharp four-reading inequality of the book, $2s\le(\sqrt{4581161}/70)\lVert\Delta G\rVert_\infty$, and $d\le2$ give $\rho\le\sqrt{4581161}/42<51$.
2. $2/25\le s\le3/5$. The zeros of the sine in the two settings are $\arccos(7/25)=2\arcsin(3/5)$ apart. If both settings had a zero strictly between the endpoints, then $2h>2\arcsin(3/5)$, against $s\le3/5$. So one setting has both endpoints on one side, and its divided difference is at least $g(0,x)\ge g(0,4/5)$. Then $\rho\le2/(2s\,g(0,4/5))\le(25/2)/g(0,4/5)<69.27$.
3. $s<2/25$ and both settings have their endpoints on one side. Here $t<41/1000$ and $Kt<1$. The two midpoints cannot both satisfy $q<3/5$, because then both would be closer than $\arcsin(3/5)$ to zeros of the cosine. So some setting has $q\ge3/5$ and $\rho\le K/g(3/5,x)<63$.
4. $s<2/25$ and one setting contains a zero. By item 2 the other setting does not. Let $m\in[0,h]$ be the distance of the midpoint from the zero and $v=\tan(m/2)/t\in[0,1]$. The other setting has $q=(7c-24y)/25$ or $q=(7c+24y)/25$, where $c=\cos m$, $y=\sin m$. As $g$ increases in $q$, the first sign is the worse one. Put $B=g((7c-24y)/25,x)$. Then

$$
\rho\le\frac{M(K,t)}{\max(A,B)} .
$$

Only branch 4 is left, a function on $0 < t<41/1000$, $0\le v\le1$.

## Rectangle cover

On a rectangle $[t_0,t_1]\times[v_0,v_1]$ monotonicity gives rational bounds: $M\le M(K,t_0)$, $B\ge$ the value with the least $q$, the least $x$ in the numerator and the largest $x$ in the denominator, and $A\ge15\,v_0(1+t_0^2)(34x_{\min}-16c_{\max})/\bigl((1+v_1^2t_1^2)(34-16c_{\min}x_{\min})^2\bigr)$. The program removes the open box

$$
0.00044 < t<0.00049,\qquad0.309 < v<0.312
$$

and splits the rest into 2985 rectangles on which these bounds give $\rho<69.41513230$. It also checks that their areas add up to the whole.

## Inside the box

Interval jets of second order on the box show the following.

- $A$ and $B$ lie between $0.25$ and $0.27$, and the two remaining divided differences are below $0.10$ and $0.12$. So the largest change of a reading is $2s\max(A,B)$.
- $A$ increases in $v$ and $B$ decreases in $v$. For every $t$ one has $A < B$ at $v=0.309$ and $A>B$ at $v=0.312$. So for each $t$ the ratio $M/\max(A,B)$ has its maximum on a unique curve $v=f(t)$ where $A=B$.
- Put $H=M/B$. On the curve, $f'=-D_t/D_v$ with $D=A-B$, and differentiating twice gives $(H(t,f(t)))''<-44500$. The first derivative is positive at the left end and negative at the right end.

Therefore there is exactly one maximizer $(t_*,v_*)$. It satisfies

$$
D=0,\qquad H_tD_v-H_vD_t=0,
$$

and after clearing the nonzero denominators these are polynomial equations over $\mathbb Q(\sqrt5)$. The root is isolated, so $t_*$, $v_*$ and $C_*=H(t_*,v_*)$ are algebraic. The value is attained: take a column pair with condition number $K$, place its greatest stretch on the bisector, and turn the detector so that the zero lies at distance $m$ on the side with $q=(7c-24y)/25$. Every other configuration has a strictly smaller ratio, up to exchanging the two lines, reflecting the picture and choosing an equivalent column pair.

The same sign tests on a tiny rectangle give

$$
0.000465068842014668 < t_*<0.000465068842014672,\quad0.3101868629539514 < v_*<0.3101868629539516,
$$

$$
69.41513230527513 < C_*<69.41513230527515 .
$$

One arc evaluated directly from the four readings gives the independent lower bound $C_*>69.41513230527$.

## Replay

~~~sh
python3 -B experiments/quantum-geometry/ch30-s08-notes/depth-three-reader-constant.py
~~~

Python standard library, exact fractions, a few seconds, 17 checks.

First posted as a discussion comment on the book repository.
