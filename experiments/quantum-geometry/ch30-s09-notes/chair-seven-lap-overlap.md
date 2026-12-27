# Overlap and notch volume of the central chair after seven laps

This note supports the paragraphs that define the readings $J$ and $L$ in Section 30.9.3 of *Geometric Intuition for Quantum Computing*, ending with the overlap and notch volumes of the seventh lap.

## 1. Setting

Put the origin at the centre of the big cube of the central chair. Let $V=[0,2]^3$, let $C=[-1,1]^3\setminus[0,1]^3$ be the central chair, and let $U=[-2,2]^3\setminus(V\cup C)$ be the union of the seven outer chairs. For the turn $R_\phi$ about the first axis,

$$
J=\operatorname{Vol}(R_\phi C\cap U),\qquad L=\operatorname{Vol}(R_\phi C\cap V).
$$

## 2. The four right-angle poses

At $\phi=0$, $J=L=0$. A turn by $90^\circ$, $180^\circ$ or $270^\circ$ permutes the cells of $[-1,1]^3$. It moves one cell of $C$ into $[0,1]^3\subset V$ and leaves the seat cell free. So $J=0$ and $L=1$. The program counts the unit panels between the central chair and $U$. There are 21 panels with 7 outer chairs in the seat, and 18 panels with 6 outer chairs in each of the three other poses.

## 3. The pose of the seventh lap

The two waist spins are $(745+144i)/\sqrt{575761}$ and $(756+65i)/\sqrt{575761}$. The second divided by the first is $(180-19i)/181$. A spin acts on vectors by twice its argument. After $n$ laps the turn of the second route relative to the first is $z^n$ with $z=((180-19i)/181)^2$. The first positive ordinate lies in $(14.134725139,14.134725145)$, so $n=\lfloor\gamma/2\rfloor=7$. Exact multiplication gives $z^7=b-ia$ with $a>b>0$ and $a^2+b^2=1$.

**Claim.** With $t=(a+b-1)/(a+b+1)$,

$$
J=6t+\frac{b^3}{2a(1+a)^2},\qquad L=1-\frac b{2a}.
$$

*Proof.* Every section perpendicular to the axis is constant in each of the two slabs of thickness 1. Let $D=[-1,1]^2$ and $Q=[0,1]^2$. The section of $C$ is $D$ in the negative slab and $D\setminus Q$ in the positive slab. The turned square $D'$ has circumradius $\sqrt2<2$ and stays in $[-2,2]^2$.

Four congruent right triangles of $D'$ lie outside $D$, one beyond each side. The corner of $D'$ has distance $a+b$ from the axis line, so the height is $h=a+b-1$. The legs make the turning angle and its complement with the side, so the base is $h(\frac ab+\frac ba)=h/(ab)$. The area is $h^2/(2ab)$. Since $2ab=(a+b)^2-1$, this equals $h/(a+b+1)=t$.

*Negative slab.* The section of $U$ is $[-2,2]^2\setminus D$. The overlap has the area $4t$.

*Positive slab.* The section of $U$ is $[-2,2]^2$ without $D$ and without the positive quadrant $[0,2]^2$. The turned section is $D'\setminus Q'$. The part of $D'$ outside $D$ has area $4t$. By the quarter-turn symmetry of $D'$, its part in the positive quadrant has area $t$, and its part in $Q'$ has area $t$. Let $B$ be the area of the part in both. The overlap has the area $4t-t-t+B=2t+B$.

*The area $B$.* The turn sends $(1,0)$ to $(b,-a)$, $(0,1)$ to $(a,b)$ and $(1,1)$ to $(a+b,b-a)$. As $b<a$, the edge from $(a,b)$ to $(a+b,b-a)$ crosses the first axis at $(1/a,0)$ and the line of first coordinate 1 at the height $b-\frac{a(1-a)}b=\frac{1-a}b$. The part of $Q'$ in the positive quadrant outside $D$ is the right triangle with the legs $\frac1a-1$ and $\frac{1-a}b$. With $1-a=b^2/(1+a)$ its area is $\frac{(1-a)^2}{2ab}=\frac{b^3}{2a(1+a)^2}$.

*The volume $L$.* Only the positive slab meets $V$. The turned full square has area 1 in the positive quadrant. The part of $Q'$ there is the part of the unit square within the angle $\arctan(b/a)<45^\circ$ of one of its sides. It has area $\frac b{2a}$. $\square$

Exact values: $0.268002<J<0.268003$ and $0.950604<L<0.950605$.

## 4. Bounded errors

Let the readings of $J$ have absolute errors of at most $\epsilon$ and those of $L$ at most $\eta$, independently in both routes. The seated route has $J=L=0$. The two sets of possible reports are rectangles, and they meet if and only if $J\le2\epsilon$ and $L\le2\eta$. For $\epsilon=\frac16$ and $\eta=\frac14$ the overlap readings alone can agree, because $J<\frac13$. The joint readings cannot, because $L>\frac12$.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair-seven-lap-overlap.py` counts the panels, multiplies the spins, and recomputes $J$ and $L$ by clipping the turned cells against all cells of $U$ and $V$ with exact rationals.

First posted as a discussion comment on the book repository.
