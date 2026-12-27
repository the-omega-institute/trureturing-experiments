# Rational points on two circles of closed frames

This note supports the statement of Section 39.11.2 that for $1/2<c<1$ the frames invariant under octant holonomy contain 23 isolated closed frames and two circles, and that the rational frames on each circle are absent at $c=2/3$, two at $c=5/9$ and dense at $c=11/20$. Program: [fixed-circle-rational-points.py](fixed-circle-rational-points.py).

## Definitions

Let $L=J_4/4$ with the all-ones matrix $J_4$ and $S=1-L$. The frames are the density matrices $\rho=U\otimes L+V\otimes S$ of size 8 with real symmetric positive semidefinite $2\times2$ matrices $U,V$ and $\operatorname{tr}U+3\operatorname{tr}V=1$. The diagonal of $\rho$ is constant on each of the two blocks of four labels. Let $0<c<1$. One beat sends $\rho$ to $R^2/Z$, where $R$ is $\rho$ with its off-diagonal entries multiplied by $c$ and $Z=\operatorname{tr}R^2$. A *closed frame* is a fixed point, that is $R^2=Z\rho$.

## 1. Counting closed frames

Let $\Delta$ be the diagonal part of $\rho$. From $R=c\rho+(1-c)\Delta$ and $R^2=Z\rho$ we get $(1-c)\Delta=R-(c/Z)R^2$. So $\Delta$ commutes with $R$ and with $\rho$.

**One block.** Consider a set of $m$ labels on which $\Delta$ has the constant value $\delta>0$ and which $\rho$ does not connect to other labels. The eigenvalues of $R$ there are roots of $r^2-(Z/c)r+(1-c)\delta Z/c=0$. If there is only one eigenvalue, then $R=\delta$, $\rho=\delta$ and $\delta=Z$. This is the *flat* case. Otherwise let $\Pi$ be the projector for the larger eigenvalue $tr_-$, $t>1$, and $k$ its rank. The diagonal of $\Pi$ is constant and equals $\kappa=k/m$. The sum of the two roots is $(1+t)r_-=Z/c$. The trace gives $\delta=r_-(\kappa t+1-\kappa)$. Inserting this in the product $tr_-^2=(1-c)\delta Z/c$ gives

$$
(1-c)\kappa t^2-ct+(1-c)(1-\kappa)=0 .\qquad(1)
$$

Conversely a projector of rank $k$ with constant diagonal and a root $t>1$ give a solution. The trace fixes the scale. The eigenvalues of $\rho$ are $r^2/Z$ and have the ratio $t^2$.

For $c>\frac12$ the left side of (1) at $t=1$ is $1-2c<0$. So for each $\kappa\in(0,1)$ there is exactly one root $t>1$.

**Different populations.** If $\Delta$ has different values on the two blocks, $\rho$ splits into the blocks. On a block it is $uL+vS$. So the block is empty, flat, or has the upper projector $L$ ($\kappa=\frac14$) or $S$ ($\kappa=\frac34$). These are $q=4$ types for $c>\frac12$. Their values of $\delta/Z$ are different. For the empty and the flat type they are 0 and 1. In general the numbers $r/Z$ are the roots of a quadratic equation that is determined by $\delta/Z$. For $\delta/Z=1$ one root is 1, and the mean $\delta/Z$ of two different eigenvalues cannot equal one of them. So no other type has the value 1. If the types $\kappa=\frac14,\frac34$ had the same value, they would have the same two roots with different weights but the same mean, which is impossible. So each ordered pair of different types gives exactly one closed frame, and equal types give equal populations. This gives $4\cdot3=12$ closed frames.

**Equal populations.** Now $\delta=\frac18$ and $m=8$. The flat case gives $\rho=\frac18$. Otherwise $\Pi=M\otimes L+N\otimes S$ with projectors $M,N$ of size 2, and its diagonal is constant exactly if

$$
M_{aa}+3N_{aa}=\tfrac k2\quad(a=1,2),\qquad k=\operatorname{rank}M+3\operatorname{rank}N .
$$

- If exactly one of $M,N$ has rank 1, its diagonal must be $(\frac12,\frac12)$. There are two such projectors. This happens for $k=1,3,5,7$ and gives 8 frames.
- If neither has rank 1, then $k=2$ or $k=6$ and there is one frame each.
- If both have rank 1, then $k=4$. The projector $M$ is arbitrary and $N_{11}=(2-M_{11})/3\in[\frac13,\frac23]$. So $N_{12}=\pm\sqrt{N_{11}N_{22}}$ is never zero, and each sign gives a circle of frames.

In total there are $12+1+8+2=23$ closed frames outside the circles. Together with the two circles they form a closed set in which these points are isolated. For $c=\frac12$, equation (1) has the roots $1$ and $(1-\kappa)/\kappa$. So only $\kappa<\frac12$ counts, there are three types, and the total is $6+1+2+1+2=12$ without a circle.

## 2. Coordinates on the circles

For $k=4$ we have $\kappa=\frac12$ and (1) reads $(1-c)(t^2+1)=2ct$. Write $\rho=\frac18+\varepsilon(\Pi-\frac12)$, where $\varepsilon$ is the difference of the two eigenvalues of $\rho$. Their sum is $\frac14$ and their ratio $t^2$. So

$$
D:=16\varepsilon^2=\Bigl(\frac{t^2-1}{t^2+1}\Bigr)^2=1-\frac{(1-c)^2}{c^2}=\frac{2c-1}{c^2}.
$$

Let $U=4\varepsilon(2M_{11}-1)$, $V=8\varepsilon M_{12}$ and $W=24\varepsilon N_{12}$. Since $2N_{11}-1=-(2M_{11}-1)/3$, the conditions that $M$ and $N$ are projectors of rank 1 become

$$
U^2+V^2=D,\qquad U^2+W^2=9D .\qquad(2)
$$

The sign of $W$ selects the circle, and on it $(U,V)$ runs over a circle of radius $\sqrt D$. The entries of $\rho$ are $\frac18$ plus rational multiples of $U,V,W$. So $\rho$ is rational exactly if $U,V,W$ are rational. From now on $c$ is rational.

## 3. Theorem

*For rational $1/2<c<1$ exactly one of the following holds.*

1. *There is no rational frame on the circles.*
2. *$D$ is a rational square. Then each circle has exactly two rational frames.*
3. *$D$ is not a rational square and the rational frames are dense on each circle.*

*Each case occurs for a dense set of $c$. In particular case 1 holds for $c=2/3$, case 2 for $c=5/9$ and case 3 for $c=11/20$.*

**The curve.** Let $E_D$ be the elliptic curve $y^2=x(x-D)(x-9D)$. A rational solution of (2) gives the rational point $P=(U^2,UVW)$ with $0\le x\le D$.

**Torsion.** The rational torsion points of $E_D$ are the four points of order at most 2. A point $(e,0)$ is twice a rational point exactly if the differences of $e$ and the other two roots are squares. (Silverman, *The Arithmetic of Elliptic Curves*, Proposition X.1.4.) For $e=0$ and $e=D$ one difference is negative. For $e=9D$ the differences $9D$ and $8D$ have the ratio $9/8$, which is not a square. So there is no point of order 4. With $z=x/D$, a point of order 3 satisfies

$$
3z^4-40z^3+54z^2-81=0 .
$$

The leading coefficient is a unit at 5, so a rational root is integral at 5. But the polynomial has no root modulo 5. By Mazur's theorem (B. Mazur, "Modular curves and the Eisenstein ideal", *Publ. Math. IHÉS* 47, 1977) a torsion group that contains all points of order 2 is $\mathbb Z/2\times\mathbb Z/2n$ with $n\le4$. Without points of order 3 or 4 only $n=1$ remains.

**$D$ not a square.** Let (2) have a rational solution. If $U=0$ or $V=0$, then $D$ would be a square. If $W=0$, then $U^2=9D>D$. So $UVW\ne0$ and $P$ does not have order 2. It has infinite order. The real curve has two components. The one with $0\le x\le D$ does not contain the identity and contains $P$. The even multiples of $P$ are dense in the identity component, which is a circle group. So the odd multiples $(2n+1)P$ are dense in the component of $P$. The map from $E_D(\mathbb Q)$ to the classes of $(x,\,x-D,\,x-9D)$ modulo squares is a homomorphism with values in classes of order 2. (Same proposition.) At $P$ the classes are $(1,-1,-1)$. So for every odd multiple $x$, $D-x$ and $9D-x$ are rational squares. Their roots, with arbitrary signs, solve (2). The resulting values $U=\pm\sqrt x$ are dense in $[-\sqrt D,\sqrt D]$. With both signs of $V$ and a fixed sign of $W$ the solutions are dense on each circle.

**$D$ a square.** Division of $U,V,W$ by $\sqrt D$ reduces to $D=1$. The rank of $E_1(\mathbb Q)$ is 0, as shown next. So $x\in\lbrace0,1,9\rbrace$. For $U^2=0$ we get $V=\pm1$, $W=\pm3$. For $U^2=1$ we would need $W^2=8$. For $U^2=9$ we would need $V^2=-8$. So there are exactly four solutions, two for each sign of $W$.

*Rank 0.* Use the descent for the curve $E:y^2=x(x^2-10x+9)$ and the isogenous curve $E':y^2=x(x^2+20x+64)$. The rank $r$ satisfies $2^r=|\alpha(E)|\,|\alpha(E')|/4$, where $\alpha$ is the class of $x$ modulo squares and $\alpha(0,0)$ is the class of the constant coefficient. (Silverman and Tate, *Rational Points on Elliptic Curves*, Section III.6.) For $E$ the classes divide 9. Negative classes are impossible because $x\ge0$ on $E$. The class 3 needs coprime integers $u,v$ with $n^2=3u^4-10u^2v^2+3v^4$. If 3 divides neither, the right side is 2 modulo 3. If 3 divides exactly one, it is 3 modulo 9. Neither is a square. So $|\alpha(E)|=1$. For $E'$ the classes divide 64, so they are among $\pm1,\pm2$. The points $(-4,0)$ and $(8,48)$ give the classes $-1$ and $2$. So $|\alpha(E')|=4$ and $r=0$.

**The examples.** For $c=2/3$ we have $D=\frac34$. A rational solution of $U^2+V^2=\frac34$ would give coprime integers with $x^2+y^2=3z^2$, and then 3 divides all three. For $c=5/9$ we have $D=\frac9{25}$. The four solutions are $(0,\pm\frac35,\pm\frac95)$. For $c=11/20$ we have $D=\frac{40}{121}=10\,(\frac2{11})^2$, which is not a square, and $(U,V,W)=\frac2{11}(3,1,9)$ is a solution.

**Density in $c$.** For $c=(1+er^2)/2$ with rational $r$ we have $D=e(r/c)^2$. The solutions of (2) for $D$ and for $e$ differ by the factor $r/c$. So all these $c$ with $0<r<1/\sqrt e$ belong to the case of $e$, and they are dense in $(\frac12,1)$. Take $e=3,1,10$. $\square$

The three cited results on elliptic curves are standard. The citations were not checked against the originals.

## What the program checks

It recomputes the counts $23+2$ and $12$ for several $c$. It verifies with exact $8\times8$ matrices that the stated solutions of (2) are closed frames. For $c=11/20$ it computes the first 12 odd multiples of $P$ and the corresponding rational solutions. It also checks the congruences and the points used in the descent.

First posted as discussion comments on the book repository.
