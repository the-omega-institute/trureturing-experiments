# Noise that confuses two separated heights near the four-prime threshold

This note supports the second half of the paragraph "The two menus lose accuracy in different ways" in section 30.8.3 of *Geometric Intuition for Quantum Computing*, from "Closer to the quadruple's correction threshold" to its end. The reduction is a written proof. The exclusions and the numbers are certified in ball arithmetic. This is not a Lean verification.

## Setting

Use the model of [the closed-window note](closed-window-height-error.md) with the menu $(2,3,5,7)$, center $1000$, one arbitrary corrupt block and coordinate errors at most $\varepsilon$ in the others. Put $h_p=\pi/(2\log p)$ and

$$
x=1239h_7-h_5,\qquad y=1239h_7+h_5,\qquad r_0=y-1000=1.133500394459\ldots .
$$

The window has half-width $r_0-\eta$ with $0\le\eta\le2^{-18}$, so its right end is $y-\eta$. By Proposition 4 of that note, the closed window with $\eta=0$ contains exactly one pair of different heights with equal readings in two blocks, namely $(x,y)$.

By Proposition 1 of that note two heights can share a report exactly when at least two blocks differ by at most $2\varepsilon$ in the maximum norm. The worst error $R(\eta,\varepsilon)$ is half the largest distance of such a pair. Let $E(\eta)$ be the least $\varepsilon$ for which two heights at distance at least $h_5$ share a report.

## Only a neighbourhood of $(x,y)$ matters

**Certificate 1.** Let $g < z$ lie in the window with $\eta=0$ and $z-g\ge h_5$. If they share a report for some $\varepsilon\le10^{-5}$, then $\lvert g-x\rvert,\lvert z-y\rvert<1/512$.

The program bisects $[998.8,1001.2]^2$. A box is dropped if it misses the domain, or if in at least three blocks one coordinate differs by more than $2\cdot10^{-5}$ on the whole box. All remaining boxes lie in the neighbourhood. This takes 259 boxes.

In the neighbourhood the blocks of 2 and 3 differ by more than $2\cdot10^{-5}$, so both blocks 5 and 7 must fit. Define there

$$
\phi_5(g)=-\frac{15\lvert\sin(2g\log5)\rvert}{34+16\cos(2g\log5)},\qquad\phi_7(g)=-\frac{15\lvert\sin(2g\log7)\rvert}{34-16\cos(2g\log7)} .
$$

On $x\pm1/512$ one has $\phi_7'>\phi_5'>0$, $\phi_7'>1$, and the derivative of the other coordinate of each block is smaller in absolute value. So the block differences for two heights near $x$ are the differences of $\phi_5$ and $\phi_7$.

Write $z=y-t$. Since $z$ is in the window, $t\ge\eta$. Prime 5 has the period $2h_5=y-x$, so its reading at $y-t$ is that at $x-t$. Prime 7 is symmetric about $1239h_7=(x+y)/2$, so its reading at $y-t$ is that at $x+t$. The two block differences are therefore

$$
\lvert\phi_5(g)-\phi_5(x-t)\rvert,\qquad\lvert\phi_7(x+t)-\phi_7(g)\rvert .\tag{1}
$$

## The threshold $E(\eta)$

**Proposition 1.** For $0\le\eta\le2^{-18}$ let $u\in[-\eta,\eta]$ be the unique solution of

$$
\phi_5(x+u)-\phi_5(x-\eta)=\phi_7(x+\eta)-\phi_7(x+u).
$$

Then $E(\eta)$ is half the common value, and $(x+u,y-\eta)$ is the only ordered pair that shares a report at this noise and has distance at least $h_5$.

*Proof.* Fix $t$. Outside $[x-t,x+t]$, moving $g$ to the nearer end lowers both numbers in (1). Inside, the first increases and the second decreases strictly in $g$. So their maximum is least at the unique point where they agree. Let $b(t)$ be this value. When $t$ grows, for fixed $g$ in the old interval both numbers grow, and in the added parts the distance to the far end exceeds the old balanced value. So $b$ is strictly increasing and $t=\eta$ is optimal. The left height lies in the window because $x$ is an interior point at distance more than $1/512$ from its left end. The distance is at least $2h_5-2\eta>h_5$. Finally $b(\eta)/2\le b(2^{-18})/2=2.1532250\ldots\cdot10^{-6}<10^{-5}$, so Certificate 1 applies. $\square$

**Expansion.** Let $A_i,B_i$ be the Taylor coefficients of $\phi_5,\phi_7$ at $x$ and $T=A_1+B_1$. Both functions are analytic at $x$ and $T>0$, so $u$ is analytic in $\eta$. Comparing coefficients in the balance equation gives $u=k\eta+v\eta^2+w\eta^3+O(\eta^4)$ with

$$
k=\frac{B_1-A_1}T,\quad v=\frac{(1-k^2)(A_2+B_2)}T,\quad w=\frac{(1-k^3)B_3-(1+k^3)A_3-2kv(A_2+B_2)}T .
$$

Hence $E(\eta)=c_1\eta+c_2\eta^2+c_3\eta^3+O(\eta^4)$ with

$$
c_1=\frac{A_1(1+k)}2=\frac{A_1B_1}{A_1+B_1},\quad c_2=\frac{A_1v+A_2(k^2-1)}2,\quad c_3=\frac{A_1w+2A_2kv+A_3(1+k^3)}2 .
$$

The certified values are

$$
c_1=0.56444949\ldots,\qquad c_2=1.44858987\ldots,\qquad c_3=-1.25758502\ldots .
$$

As a cross-check, solving the balance equation directly at $\eta=2^{-16},2^{-22},2^{-28}$ gives $(E-c_1\eta-c_2\eta^2)/\eta^3=-1.257934\ldots,-1.257590\ldots,-1.257585\ldots$.

## Above the threshold

**Proposition 2.** Let $0\le\eta\le2^{-18}$ and $E(\eta)\le\varepsilon\le10^{-5}$. Let $g_*$ be the solution of $\phi_7(g_*)=\phi_7(x+\eta)-2\varepsilon$ near $x$. Then $(g_*,y-\eta)$ is the unique farthest ordered pair that shares a report, and $R(\eta,\varepsilon)=(y-\eta-g_*)/2$.

*Proof.* The program checks that $g_*$ stays within $1/1024$ of $x$ and inside the window for all these parameters. Let $(g,y-t)$ share a report at distance at least $h_5$. By (1), $\phi_7(g)\ge\phi_7(x+t)-2\varepsilon\ge\phi_7(x+\eta)-2\varepsilon$, so $g\ge g_*$, and $y-t\le y-\eta$. Equality in both holds only for the stated pair. It remains to see that this pair fits in block 5. Let $g_0=x+u$ be the balanced height. As $\varepsilon\ge E(\eta)$, $g_*\le g_0$. If $g_*\ge x-\eta$, then $\phi_5(g_*)-\phi_5(x-\eta)\le\phi_5(g_0)-\phi_5(x-\eta)=2E(\eta)\le2\varepsilon$. If $g_*<x-\eta$, then by $\phi_5'<\phi_7'$ the difference $\phi_5(x-\eta)-\phi_5(g_*)$ is at most $\phi_7(x-\eta)-\phi_7(g_*)\le2\varepsilon$. The distance of the pair exceeds $h_5$, so closer pairs do not matter. $\square$

So the upper height is always the right end of the window, and the lower height is found by inverting the dominant coordinate of prime 7. The error equals $h_5$ exactly when $g_*=x-\eta$, that is, at

$$
\varepsilon=\tfrac12\bigl(\phi_7(x+\eta)-\phi_7(x-\eta)\bigr).
$$

At $\eta=2^{-18}$ the separated pair first appears at $\varepsilon=2.1532250\ldots\cdot10^{-6}$ with error $0.97598835\ldots$, and the error reaches $h_5=0.97599063\ldots$ at $\varepsilon=5.3488447\ldots\cdot10^{-6}$.

## Below the threshold

**Proposition 3.** Let $0<\eta\le2^{-18}$ and $0\le\varepsilon < E(\eta)$. Then $R(\eta,\varepsilon)\le3\varepsilon$. Along every sequence of such parameters with $\varepsilon>0$ and $\varepsilon\to0$, $R(\eta,\varepsilon)/\varepsilon\to2.96365061\ldots$.

*Proof.* Pairs that share a report have distance below $h_5$ by the definition of $E$. Certificate 2: no pair at distance between $1/1024$ and $h_5$ in the window with $\eta=0$ shares a report for $\varepsilon\le10^{-5}$. This is the same bisection, with 42873 boxes and none left over. So only distances below $1/1024$ remain. Certificate 3: cut the window into 4096 cells and extend each to the right by $1/1024$. On every extended cell at least three blocks have a coordinate that is differentiable there with derivative of absolute value above $1/3$. By the mean value theorem these three blocks differ by more than $\lvert g-z\rvert/3$. One of the two fitting blocks is among them, so $\lvert g-z\rvert<6\varepsilon$ for $\varepsilon>0$, and $g=z$ for $\varepsilon=0$. This proves $R\le3\varepsilon$.

For the limit, follow the proof of Theorem 5 in [the closed-window note](closed-window-height-error.md). The worst pairs contract to a point of the window by the first part. The second smallest speed exceeds $2/5$ on the whole window with $\eta=0$. That window has eight folds, all in the interior of every window considered: 441 of prime 2, 699 and 700 of prime 3, 1024 and 1025 of prime 5, 1238 to 1240 of prime 7. Among them number 1025 of prime 5 leaves the smallest speed, $\kappa=0.33742\ldots$, in the block of prime 2. So the ratio has upper limit at most $1/\kappa=2.96365061\ldots$. Chords symmetric about this fold give the matching lower limit, uniformly in $\eta$, because the fold and the chords do not depend on $\eta$. $\square$

**Corollary.** Let $\eta\downarrow0$. With noise $\varepsilon=c_1\eta+c_2\eta^2$ the worst error tends to $h_5$. With $\varepsilon=c_1\eta$ it tends to 0.

*Proof.* As $c_3<0$, the first noise exceeds $E(\eta)$ for small $\eta$. Proposition 2 applies and $g_*\to x$, so $R\to(y-x)/2=h_5$. As $c_2>0$, the second noise is below $E(\eta)$ for small $\eta$, and Proposition 3 gives $R\le3\varepsilon\to0$. $\square$

## Replay

~~~sh
python -B experiments/quantum-geometry/ch30-s08-notes/separated-pair-threshold.py
~~~

Needs python-flint 0.9.0. A few seconds, 21 checks.

First posted as a discussion comment on the book repository.
