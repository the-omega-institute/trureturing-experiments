# Five exposures of the prime clocks and the two missing parity words

This note supports the paragraphs on the time words of the six prime clocks in Section 30.9.4 of *Geometric Intuition for Quantum Computing*: the word counts, the tolerance $\pi(1-\frac5{2\log13})$ for changes at single exposures, and the opening of the common step at $\lambda_*=\frac{21}{8\log13}$.

## 1. Words of the clocks

At exposure $j=0,1,\dots$ the clock of the prime $p$ has the phase $u_p+j\lambda\log p$ (in turns, modulo 1). The phases $u_p$ are independent and uniform. The bit is 0 if the cosine of the phase is positive and 1 if it is negative. For the three clocks $7,11,13$ only the sum of the bits modulo 2 is kept at each exposure. Words are counted if they have positive probability. Masks put the first exposure in the lowest binary place.

**One clock.** The bits change where $u_p\equiv\pm\frac14-j\lambda\log p$. Let $\lambda=1$. As $\log p$ is irrational, the $2m$ points of $m$ exposures are distinct and cut the circle into $2m$ open arcs. The set of $u_p$ with a given word is an intersection of open half circles. If it is not empty, it is one arc. So different arcs have different words, and one clock has $2m$ words. The six phases are independent, so the full address has $(2m)^6$ words.

**Three clocks.** The program orders the points with rational enclosures of the logarithms, lists the words of the clocks and adds them modulo 2. For $m=4$ all 16 words occur. For $m=5$ there are 30, and $01010$ and $10101$ are missing. Shifting one clock by half a turn exchanges these two words, so it is enough to treat $01010$, the mask 10.

## 2. A height change at each exposure

One step $\lambda=1$ corresponds to the height $2\pi$. Let the $j$-th exposure be moved by the height $e_j$, the same for all three clocks. This adds $e_j\log p/(2\pi)$ to the phase.

**Claim 1.** The infimum of $\max_j\lvert e_j\rvert$ over all changes for which one of the two missing words has positive probability is

$$
E=\pi\Bigl(1-\frac5{2\log13}\Bigr)=0.07955105\ldots
$$

*Proof.* Let the clock $p$ show the word $w$. Then $u_p$ is within a quarter turn of each of the five centres $\frac{w_j}2-j\log p-\frac{e_j\log p}{2\pi}$. So the moved centres lie in an open arc of length $\frac12$, and the unmoved centres lie in an arc shorter than $\frac12+\frac{e\log p}\pi$ with $e=\max_j\lvert e_j\rvert$. The shortest arc that contains the unmoved centres has the length $1-G$, where $G$ is their largest gap. Hence

$$
e>\frac{2\pi}{\log p}\Bigl(\frac14-\frac G2\Bigr)
$$

whenever the right side is not negative. For each of the $32^2$ ways to write the mask 10 as $a\oplus b\oplus c$ the program takes the largest of the three bounds. In every case it is above $E$, or it comes from the clock 13 with $G=3-\log13$. In the second case the bound is $\pi\bigl((\frac12-3)/\log13+1\bigr)=E$ exactly.

The masks $(1,9,2)$ reach the bound. With the changes $(0,0,0,e,-e)$ and $e$ slightly above $E$ the moved centres of each of the three clocks lie in an open arc shorter than $\frac12$. For $p=13$ the arc has the length $\frac12$ at $e=E$ and gets shorter as $e$ grows; for 7 and 11 there is room at $e=E$ already. $\square$

## 3. A common step

Now all exposures stay equally spaced and only the common step $\lambda$ grows from 1.

**Claim 2.** Let $P(\lambda)$ be the probability of $01010$. Then $P(\lambda)=0$ for $1\le\lambda\le\lambda_*=\frac{21}{8\log13}=1.02341202\ldots$, and for $\lambda_*<\lambda<\frac2{\log7}$

$$
P(\lambda)=8\,(2-\lambda\log7)\Bigl(\frac52-\lambda\log11\Bigr)\Bigl(4\lambda\log13-\frac{21}2\Bigr)>0 .
$$

The same holds for $10101$. The right derivative at $\lambda_*$ is $32\log13\,(2-\lambda_*\log7)(\frac52-\lambda_*\log11)=0.03218969\ldots$

*Proof.* The order of the ten points of a clock can change only where two of them meet. Two points of the exposures $i<j$ meet if and only if $(j-i)\lambda\log p\in\frac12\mathbb Z$. So $\lambda\log p=\frac h{2d}$ with an integer $h$ and $1\le d\le4$. Between 1 and $\frac2{\log7}$ this happens only at $\lambda_*$ for the clock 13, and at $\frac2{\log7}$ itself. Between such values each arc length has the form $A+B\lambda\log p$ with fixed rational $A,B$, and the words of the arcs do not change. The program reads off the arcs at one point of each interval. Below $\lambda_*$ no triple of words gives the mask 10. Above it there are eight, with the masks

$$
(3,13,4),(3,18,27),(7,9,4),(7,22,27),(28,13,27),(28,18,4),(24,9,27),(24,22,4).
$$

Each has the three arc lengths in the formula. The probability is continuous in $\lambda$, so it is zero at $\lambda_*$. $\square$

## 4. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/prime-clock-words.py` works with rational enclosures of $\log p$ and $\pi$. It fails if two points are too close to be ordered.

First posted in two discussion comments on the book repository.
