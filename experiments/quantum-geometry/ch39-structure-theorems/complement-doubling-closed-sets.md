# Finite sets of readings closed under complement and doubling

The step from one unit quaternion to another has a reading $s$ between 0 and 1: 0 for no change, 1/2 for a quarter turn, 1 for the antipode. Two operations act on readings. The complement sends $s$ to $1-s$. Taking the same step twice sends $s$ to $4s(1-s)$. Chapter 39 of *Geometric Intuition for Quantum Computing* builds a table on the three readings 0, 1/2, 1. This note asks whether the two operations force these values. The answer is: not by themselves. There are exactly five finite nonempty sets of rational numbers that are closed under both operations. Among them $\lbrace0,\frac12,1\rbrace$ is the only one with three elements and the smallest one that contains the balanced value 1/2. The uniqueness of the triple does not depend on rationality and holds in every field in which $2\ne0$. Rationality begins to matter for sets of four elements, where the square roots of 3 and 5 give two more sets. The note also treats steps repeated $n$ times for any $n$, and readings in number fields. The set of possible rational values is classical. The classification of the closed sets is a short consequence of it.

## 1. The question

[Section 39.6](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s30-past-present-future-rational-jet-triad.md) of the book measures the progress of a step from $x_0$ to $x$ on the three-sphere by $s=1-\kappa(x_0,x)$ with $\kappa(x_0,x)=\frac{1+\langle x_0,x\rangle}2$. It assigns the values $0,\frac12,1$ to past, present and future. The value $\frac12$ is found as the solution of $s=1-s$. The value 1 is found by doubling: the section uses $\kappa_2=(2\kappa_1-1)^2$ for a step taken twice, which is $s_2=4s_1(1-s_1)$. The section presents these three columns as the minimal skeleton of its model.

So the values are tied together by two maps. This suggests a precise question.

- Which finite sets of rational readings are mapped into themselves by $s\mapsto1-s$ and by $s\mapsto4s(1-s)$? Is $\lbrace0,\frac12,1\rbrace$ the only one?
- Does the answer change for other numbers of steps, for real or complex readings, or if the complement is dropped?

## 2. Definitions

**Readings.** $S^3$ is the group of unit quaternions. The reading of the step from $x_0$ to $x_1$ is

$$
s=1-\kappa(x_0,x_1)=\frac{1-\langle x_0,x_1\rangle}2=\frac{1-\operatorname{Re}q}2,\qquad q=x_0^{-1}x_1 .
$$

If $\theta$ is the angle between $x_0$ and $x_1$, then $s=\frac{1-\cos\theta}2=\sin^2\frac\theta2$. The angles 0°, 60°, 90°, 120°, 180° have the readings $0,\frac14,\frac12,\frac34,1$. The *reading of a unit quaternion* $q$ is $\frac{1-\operatorname{Re}q}2$.

Repeating the step gives the sequence $x_{m+1}=x_mx_{m-1}^{-1}x_m$. This is the rule that continues a step with equal length and direction, used in the note on the [handed second-order law](handed-second-order-law-and-bracket-closure.md). By induction $x_m=x_0q^m$. So the reading of $x_0\to x_m$ is the reading of $q^m$.

**Step maps.** Let $r(s)=1-s$. The *step map* $S_n$ for $n$ steps is the integer polynomial defined by

$$
S_0(s)=0,\qquad S_1(s)=s,\qquad S_{n+1}(s)=2(1-2s)S_n(s)-S_{n-1}(s)+2s .
$$

These are the spread polynomials, which the book uses in [Section 24.3.1.4](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch24-s03-golden-self-reference.md). They satisfy $S_n(\sin^2t)=\sin^2(nt)$. In particular $D(s):=S_2(s)=4s(1-s)$ is doubling, also known as the logistic map with parameter 4, and $S_3(s)=s(3-4s)^2$. Section 8 shows that $S_m(s)$ is the reading of $q^m$ if $s$ is the reading of $q$.

**Closed sets.** A subset $T$ of a field is *closed under* a map $f$ if $f(t)\in T$ for every $t\in T$. For a set $\Sigma$ of integers $n\ge2$ we say that $T$ is *closed under* $\Sigma$ if it is closed under $r$ and under $S_n$ for every $n\in\Sigma$. The *orbit* of $s$ under $f$ is $s,f(s),f(f(s)),\dots$.

**Notation.** $\varphi$ is Euler's function, $\zeta_N=e^{2\pi\mathrm i/N}$, and $g=\frac{1+\sqrt5}2$.

## 3. Results

**Theorem 1 (the question).** Let $T$ be a finite nonempty set of rational numbers. It is not assumed that $T$ lies in $[0,1]$.

1. $T$ is closed under $r$ and $D$ if and only if it is a union of some of the sets $\lbrace0,1\rbrace$, $\lbrace0,\frac12,1\rbrace$, $\lbrace\frac14,\frac34\rbrace$. So there are exactly five such sets:

$$
\lbrace0,1\rbrace,\quad\lbrace0,\tfrac12,1\rbrace,\quad\lbrace\tfrac14,\tfrac34\rbrace,\quad\lbrace0,\tfrac14,\tfrac34,1\rbrace,\quad\lbrace0,\tfrac14,\tfrac12,\tfrac34,1\rbrace .
$$

2. In particular $\lbrace0,\frac12,1\rbrace$ is the only one with three elements, and it is contained in every one that contains $\frac12$.
3. If $T$ is only required to be closed under $D$, then still $T\subseteq\lbrace0,\frac14,\frac12,\frac34,1\rbrace$. There are exactly eleven such sets. They are the nonempty unions of one of $\varnothing$, $\lbrace0\rbrace$, $\lbrace0,1\rbrace$, $\lbrace0,\frac12,1\rbrace$ and one of $\varnothing$, $\lbrace\frac34\rbrace$, $\lbrace\frac14,\frac34\rbrace$. Three of them have three elements: $\lbrace0,\frac12,1\rbrace$, $\lbrace0,\frac34,1\rbrace$, $\lbrace0,\frac14,\frac34\rbrace$.

**Theorem 2 (other fields).** Let $F$ be a field with $2\ne0$ and let $n\ge2$ be even.

1. Every subset of $F$, finite or not, that is closed under $r$ and $S_n$ and contains $\frac12$ contains $\lbrace0,\frac12,1\rbrace$.
2. Every finite subset of $F$ with an odd number of elements that is closed under $r$ and $S_n$ contains $\lbrace0,\frac12,1\rbrace$. So $\lbrace0,\frac12,1\rbrace$ is the only subset of $F$ with three elements that is closed under $r$ and $S_n$.
3. For $n=2$ no set with one element is closed. The closed sets with two elements are $\lbrace0,1\rbrace$ and $\lbrace\frac14,\frac34\rbrace$. They coincide if and only if $F$ has characteristic 3.
4. For $n=2$ the closed sets with four elements are the following, and they are pairwise different:
   - (a) $\lbrace0,\frac14,\frac34,1\rbrace$, if $3\ne0$ in $F$;
   - (b) $\lbrace\frac14,\frac34,\frac{2-\rho}4,\frac{2+\rho}4\rbrace$ with $\rho^2=3$, if 3 is a nonzero square in $F$;
   - (c) $\lbrace\frac{2-\gamma}4,\frac{2+\gamma}4,\frac{1+\gamma}4,\frac{3-\gamma}4\rbrace$ with $\gamma^2=\gamma+1$, if 5 is a nonzero square in $F$.

So over $\mathbb C$ or $\mathbb R$ there are three closed sets with four elements, and over $\mathbb Q$ there is one. For doubling, rationality starts to matter at four elements. This last remark is special to $n=2$. For $n=4$ the pair $\lbrace\frac{2-g}4,\frac{2+g}4\rbrace$ of irrational numbers is already closed under $r$ and $S_4$.

**Theorem 3 (all numbers of steps).** Let $\Sigma$ be a nonempty set of integers $n\ge2$. Put

- $A=\lbrace0,1\rbrace$,
- $H=\lbrace\frac12\rbrace$ if every $n\in\Sigma$ is odd, and $H=\lbrace0,\frac12,1\rbrace$ otherwise,
- $W=\lbrace\frac14,\frac34\rbrace$ if no $n\in\Sigma$ is divisible by 3, and $W=\lbrace0,\frac14,\frac34,1\rbrace$ otherwise.

A finite nonempty set $T\subset\mathbb Q$ is closed under $\Sigma$ if and only if it is a union of some of $A,H,W$. The number of these sets is

| | no $n\in\Sigma$ divisible by 3 | some $n\in\Sigma$ divisible by 3 |
| --- | ---: | ---: |
| every $n\in\Sigma$ odd | 7 | 5 |
| some $n\in\Sigma$ even | 5 | 4 |

Moreover:

1. $\lbrace0,\frac12,1\rbrace$ is the only closed set with three elements if and only if some $n\in\Sigma$ has $\gcd(n,6)>1$. Otherwise there is exactly one more, $\lbrace\frac14,\frac12,\frac34\rbrace$.
2. The smallest closed set that contains $\frac12$ is $H$.

**Theorem 4 (number fields).** Let $K$ be a subfield of $\mathbb C$, and let $\mathcal N(K)$ be the set of all $N\ge1$ with $\mathbb Q(\zeta_N)\cap\mathbb R\subseteq K$.

1. For every $n\ge2$ the points of $K$ with a finite orbit under $S_n$ are the numbers

$$
\frac{1-\cos(2\pi a/N)}2,\qquad N\in\mathcal N(K),\ \gcd(a,N)=1 .
$$

So this set does not depend on $n$. It contains every finite subset of $K$ that is closed under some $S_n$ with $n\ge2$.

2. If $K$ has finite degree $d$ over $\mathbb Q$, then every $N\in\mathcal N(K)$ with $N\ge3$ satisfies $\frac{\varphi(N)}2\mid d$ and $N\le8d^2$. The number of points in Part 1 is $2+\frac12\sum\varphi(N)$, where the sum runs over all $N\in\mathcal N(K)$ with $N\ge3$.
3. For quadratic fields the numbers are as follows. A closed set here is a nonempty finite subset of $K$ that is closed under $r$ and $D$.

| $K$ | $\mathcal N(K)$ besides 1, 2, 3, 4, 6 | points with finite orbit | closed sets |
| --- | --- | ---: | ---: |
| $\mathbb Q(\sqrt2)$ | 8 | 7 | 7 |
| $\mathbb Q(\sqrt3)$ | 12 | 7 | 8 |
| $\mathbb Q(\sqrt5)$ | 5, 10 | 9 | 11 |
| every other quadratic field | none | 5 | 5 |

**Theorem 5 (steps with a rational reading).** Let $q$ be a unit quaternion with reading $s$.

1. The reading of $q^m$ is $S_m(s)$ for every $m\ge0$.
2. Let $s$ be rational. Then $q$ has finite order if and only if $s\in\lbrace0,\frac14,\frac12,\frac34,1\rbrace$. The order is then 1, 6, 4, 3, 2 in this order. All five cases occur with rational coordinates: $1$, $\frac{1+\mathbf i+\mathbf j+\mathbf k}2$, $\mathbf i$, $\frac{-1+\mathbf i+\mathbf j+\mathbf k}2$, $-1$.

**What this says about the values 0, 1/2, 1 of Section 39.6.** Closure under complement and doubling does not single out the triple. Four other finite rational sets are closed. The triple is singled out by closure together with one more requirement: that there are exactly three values, or that the set is the smallest one containing the self-dual value $\frac12$. By Theorem 2 neither rationality nor the bounds 0 and 1 have to be assumed in either case. The second family $\lbrace\frac14,\frac34\rbrace$ belongs to the steps by 60° and 120°. The complement exchanges their readings, and doubling sends both to $\frac34$. The triple is also the set of readings of all powers of a quarter turn. The theorems concern only the numbers. They say nothing about the assignment of these numbers to past, present and future or to orders of differentiation, which is a model of the book.

## 4. The trace coordinate

Let $F$ be a field with $2\ne0$ and put $x=2-4s$. This is a bijection of $F$ with inverse $s=\frac{2-x}4$. For the reading of a unit quaternion, $x=2\operatorname{Re}q=2\cos\theta$. The values $s=0,\frac14,\frac12,\frac34,1$ correspond to $x=2,1,0,-1,-2$. Define $C_n\in\mathbb Z[x]$ by

$$
C_0=2,\qquad C_1=x,\qquad C_{n+1}=x\,C_n-C_{n-1}.
$$

**Lemma 1.**

(a) $2-4S_n(s)=C_n(2-4s)$ for all $n\ge0$, and $2-4r(s)=-(2-4s)$. So in the coordinate $x$ the map $r$ becomes $x\mapsto-x$ and $S_n$ becomes $C_n$. Doubling becomes $x\mapsto x^2-2$.

(b) For $n\ge1$ the polynomial $C_n$ is monic of degree $n$, and $C_n(-x)=(-1)^nC_n(x)$.

(c) $C_n(z+z^{-1})=z^n+z^{-n}$ for every nonzero $z$ in a field.

(d) $C_n(\pm2)\in\lbrace2,-2\rbrace$. Next, $C_n(0)=0$ for odd $n$ and $C_n(0)\in\lbrace2,-2\rbrace$ for even $n$. Finally $C_n(\pm1)\in\lbrace1,-1\rbrace$ if $3\nmid n$ and $C_n(\pm1)\in\lbrace2,-2\rbrace$ if $3\mid n$.

*Proof.* (a) The first identity holds for $n=0,1$. If it holds for $n$ and $n-1$, then

$$
\begin{aligned}
(2-4s)(2-4S_n)-(2-4S_{n-1})&=2-8s-8S_n+16sS_n+4S_{n-1}\\
&=2-4\bigl(2(1-2s)S_n-S_{n-1}+2s\bigr)=2-4S_{n+1}.
\end{aligned}
$$

The second identity is $2-4(1-s)=-2+4s$. (b) and (c) follow by induction from the recursion. For (c) use $(z+z^{-1})(z^n+z^{-n})=z^{n+1}+z^{-n-1}+z^{n-1}+z^{-n+1}$. (d) By the recursion the values $C_0,C_1,C_2,\dots$ are $2,2,2,\dots$ at $x=2$. At $x=0$ they are $2,0,-2,0$ and then repeat with period 4. At $x=1$ they are $2,1,-1,-2,-1,1$ and then repeat with period 6. The values at $-2$ and $-1$ follow from (b). ∎

**Lemma 2.** Let $n\ge2$.

(a) If $x\in\mathbb Q$ has the denominator $b$ in lowest terms, then $C_n(x)$ has the denominator $b^n$ in lowest terms.

(b) If $x$ is real and $\lvert x\rvert>2$, then $\lvert C_n(x)\rvert>\lvert x\rvert$.

*Proof.* (a) Let $x=a/b$ in lowest terms and $C_n=x^n+\sum_{j<n}c_jx^j$ with integers $c_j$. Then $b^nC_n(x)=a^n+bm$ with the integer $m=\sum_{j<n}c_ja^jb^{n-1-j}$. Since $\gcd(a^n+bm,b)=\gcd(a^n,b)=1$, the integer $a^n+bm$ is coprime to $b^n$.

(b) We show $\lvert C_{m+1}(x)\rvert>\lvert C_m(x)\rvert>0$ for $m\ge0$ by induction. For $m=0$ this is $\lvert x\rvert>2>0$. If it holds for $m$, then

$$
\lvert C_{m+2}(x)\rvert\ge\lvert x\rvert\lvert C_{m+1}(x)\rvert-\lvert C_m(x)\rvert>2\lvert C_{m+1}(x)\rvert-\lvert C_{m+1}(x)\rvert=\lvert C_{m+1}(x)\rvert>0 .
$$

Hence $\lvert C_n(x)\rvert>\lvert C_1(x)\rvert=\lvert x\rvert$. ∎

**Lemma 3.** Let $n\ge2$ and let $X\subset\mathbb Q$ be finite and closed under $C_n$. Then $X\subseteq\lbrace-2,-1,0,1,2\rbrace$.

*Proof.* Let $X$ be nonempty. Choose $x\in X$ whose denominator $b$ is as large as possible. Then $C_n(x)\in X$ has the denominator $b^n$, so $b^n\le b$ and $b=1$. Hence $X\subset\mathbb Z$. Now choose $x\in X$ with $\lvert x\rvert$ as large as possible. If $\lvert x\rvert>2$, then $C_n(x)\in X$ has a larger absolute value, which is a contradiction. ∎

So a finite set of rational numbers that is closed under one single $S_n$, $n\ge2$, lies in $\lbrace0,\frac14,\frac12,\frac34,1\rbrace$. The complement is not needed for this.

## 5. Proof of Theorems 3 and 1

*Proof of Theorem 3.* Let $T$ be finite and nonempty and $X=\lbrace2-4s:s\in T\rbrace$. By Lemma 1(a) the set $T$ is closed under $\Sigma$ if and only if $X=-X$ and $C_n(X)\subseteq X$ for all $n\in\Sigma$.

Suppose that this holds. Since $\Sigma$ is not empty, Lemma 3 gives $X\subseteq\lbrace-2,\dots,2\rbrace$. As $X=-X$, the set $X$ is a union of some of the classes $P_2=\lbrace2,-2\rbrace$, $P_0=\lbrace0\rbrace$ and $P_1=\lbrace1,-1\rbrace$. Lemma 1(d) gives two implications.

- If $P_0\subseteq X$ and some $n\in\Sigma$ is even, then $C_n(0)=\pm2$ lies in $X$, so $P_2\subseteq X$.
- If $P_1\subseteq X$ and some $n\in\Sigma$ is divisible by 3, then $C_n(1)=\pm2$ lies in $X$, so $P_2\subseteq X$.

The classes $P_2,P_0,P_1$ correspond to the readings $\lbrace0,1\rbrace$, $\lbrace\frac12\rbrace$, $\lbrace\frac14,\frac34\rbrace$. So the implications say that $H\subseteq T$ if $\frac12\in T$, and that $W\subseteq T$ if $\frac14\in T$. Hence $T$ is the union of those of the sets $A,H,W$ whose class $P_2,P_0,P_1$ is contained in $X$.

Conversely, $A$, $H$ and $W$ are closed under $\Sigma$. They are symmetric under $r$. By Lemma 1(d) the map $C_n$ sends $P_2$ into $P_2$. It sends $P_0$ into $P_0$ for odd $n$ and into $P_2$ for even $n$. It sends $P_1$ into $P_1$ if $3\nmid n$ and into $P_2$ if $3\mid n$. A union of closed sets is closed.

*Counting.* If all $n\in\Sigma$ are odd and none is divisible by 3, then $A,H,W$ are disjoint and have $2^3-1=7$ nonempty unions. If some $n$ is even and none is divisible by 3, then $A\subset H$ and $W$ is disjoint from $H$. The part of a union inside $H$ is $\varnothing$, $A$ or $H$, and $W$ is added or not. This gives $3\cdot2-1=5$ nonempty sets. If all $n$ are odd and some $n$ is divisible by 3, then $A\subset W$ and $H$ is disjoint from $W$, and the count is again 5. In the last case the unions are $A$, $H$, $W$ and $H\cup W$.

*Part 1.* A symmetric set $X\subseteq\lbrace-2,\dots,2\rbrace$ with three elements contains 0, so it is $P_0\cup P_2$ or $P_0\cup P_1$. The first is always closed. The second is closed if and only if $0$ and $\pm1$ are never sent to $\pm2$. By Lemma 1(d) this means that no $n\in\Sigma$ is even and none is divisible by 3.

*Part 2.* By the classification every closed set that contains $\frac12$ contains $H$, and $H$ is closed. ∎

*Proof of Theorem 1.* For $\Sigma=\lbrace2\rbrace$ we have $H=\lbrace0,\frac12,1\rbrace$ and $W=\lbrace\frac14,\frac34\rbrace$. This gives Parts 1 and 2. If $T$ is only closed under $D$, Lemma 3 still gives $T\subseteq\lbrace0,\frac14,\frac12,\frac34,1\rbrace$. On this set $D$ acts by

$$
\tfrac12\mapsto1\mapsto0\mapsto0,\qquad\tfrac14\mapsto\tfrac34\mapsto\tfrac34 .
$$

The closed subsets of the first chain are the four sets named in Part 3, those of the second chain are the three sets named there, and $T$ is the union of one of each kind. This gives $4\cdot3-1=11$ nonempty sets. Those with three elements arise from sizes $3+0$, $2+1$ and $1+2$. ∎

## 6. Proof of Theorem 2

The identities of Lemma 1(a) and (d) have integer coefficients, so they hold in $F$.

*Part 1.* We have $S_n(\frac12)=\frac{2-C_n(0)}4$, and $C_n(0)=\pm2$ because $n$ is even. So a closed set that contains $\frac12$ contains 0 or 1, and then both, since $r$ exchanges them.

*Part 2.* The equation $1-s=s$ has the only solution $s=\frac12$. A finite set that is closed under $r$ therefore splits into pairs $\lbrace s,1-s\rbrace$ of two different elements and possibly the single element $\frac12$. If its size is odd, it contains $\frac12$, and Part 1 applies. The elements $0,\frac12,1$ are different, because $2\ne0$ and $1\ne0$. So a closed set with three elements is $\lbrace0,\frac12,1\rbrace$. This set is closed under $r$. It is closed under $S_n$, because $S_n(\frac12)\in\lbrace0,1\rbrace$ by the proof of Part 1, and $S_n(0)=\frac{2-C_n(2)}4=0$ and $S_n(1)=\frac{2-C_n(-2)}4=0$ for even $n$.

*Part 3.* The only set with one element that is closed under $r$ is $\lbrace\frac12\rbrace$, but $D(\frac12)=1\ne\frac12$. A closed set with two elements does not contain $\frac12$, since by Part 1 it would then have at least three elements. So it is $\lbrace a,1-a\rbrace$ with $a\ne\frac12$ and $D(a)\in\lbrace a,1-a\rbrace$. The equation $4a(1-a)=a$ means $a=0$ or $a=\frac34$. The equation $4a(1-a)=1-a$ means $a=1$ or $a=\frac14$. So the set is $\lbrace0,1\rbrace$ or $\lbrace\frac14,\frac34\rbrace$. Both are closed, since $D(0)=D(1)=0$ and $D(\frac14)=D(\frac34)=\frac34$. They coincide if and only if $\frac14\in\lbrace0,1\rbrace$, that is, $3=0$.

*Part 4.* Let $T$ have four elements and let $X=\lbrace2-4s:s\in T\rbrace$ be symmetric. Then $0\notin X$, because the nonzero elements come in pairs $\pm x$ of different elements. So $X=\lbrace\pm x,\pm y\rbrace$, and $u=x^2$, $v=y^2$ are different and nonzero. An element $w$ of $F$ lies in $X$ if and only if $w^2\in\lbrace u,v\rbrace$. Hence $X$ is closed under $x\mapsto x^2-2$ if and only if the map

$$
f(t)=(t-2)^2
$$

sends $\lbrace u,v\rbrace$ into itself. There are three cases.

- *Both points are fixed.* Since $f(t)-t=(t-1)(t-4)$, this means $\lbrace u,v\rbrace=\lbrace1,4\rbrace$ and $3\ne0$. Then $X=\lbrace\pm1,\pm2\rbrace$.
- *One point is fixed and the other is sent to it.* The fixed point is 1 or 4. The equation $f(t)=1$ means $t\in\lbrace1,3\rbrace$, and $f(t)=4$ means $t\in\lbrace0,4\rbrace$. Since 0 is excluded, $\lbrace u,v\rbrace=\lbrace1,3\rbrace$ with $3\ne0$. (Always $3\ne1$.) Then $X=\lbrace\pm1,\pm\rho\rbrace$ with $\rho^2=3$, and 3 must be a square in $F$.
- *The points are exchanged.* We compute $f(f(t))-t=(t-1)(t-4)(t^2-3t+1)$. The points $u,v$ are not fixed by $f$, so they are the two roots of $t^2-3t+1$. Its discriminant is 5, so $5\ne0$. The roots are $\frac{3\pm\delta}2$ with $\delta^2=5$. They lie in $F$ if and only if 5 is a square in $F$, and then they are the squares of $\gamma=\frac{1+\delta}2$ and of $\gamma-1=\frac{\delta-1}2$. Conversely, if $t$ is a root, then $f(t)=t^2-4t+4=3-t$ is the other root. So $X=\lbrace\pm\gamma,\pm(\gamma-1)\rbrace$ with $\gamma^2=\gamma+1$.

The substitution $s=\frac{2-x}4$ gives (a), (b) and (c). Replacing $\rho$ by $-\rho$, or $\gamma$ by the other solution $1-\gamma$, gives the same set. The three sets are different, because $f$ acts differently on the corresponding pairs $\lbrace u,v\rbrace$.

*The remark on $n=4$.* In the coordinate $x$ the pair is $\lbrace\pm g\rbrace$. We have $g^2-2=g-1$ and $(g-1)^2-2=-g$. So $C_4(\pm g)=C_2(C_2(\pm g))=-g$. ∎

## 7. Proof of Theorem 4

*Part 1.* Let $s\in\mathbb C$, $x=2-4s$, and let $z$ be a root of $z^2-xz+1$. Then $z\ne0$ and $x=z+z^{-1}$. By Lemma 1(c) the $i$-th iterate of $x$ under $C_n$ is $z^{n^i}+z^{-n^i}$. For nonzero $w,w'$ the equation $w+w^{-1}=w'+w'^{-1}$ means $(w-w')(ww'-1)=0$, that is, $w'=w$ or $w'=w^{-1}$. If the orbit is finite, two iterates with indices $i<j$ agree. Then $z^{n^j-n^i}=1$ or $z^{n^j+n^i}=1$, and $z$ is a root of unity. Conversely, if $z^M=1$ with $M\ge1$, the orbit has at most $M$ elements. So the points with finite orbit are the $s$ with $x=2\cos(2\pi a/N)$, $N\ge1$, $\gcd(a,N)=1$, for every $n\ge2$ alike.

It remains to see which of them lie in $K$. Let $z=\zeta_N^a$ with $\gcd(a,N)=1$, so that $\mathbb Q(z)=\mathbb Q(\zeta_N)$. For $N\ge3$ the number $z$ is not real. So $\mathbb Q(x)\subseteq\mathbb Q(z)\cap\mathbb R\ne\mathbb Q(z)$. Since $z^2-xz+1=0$, the degree of $\mathbb Q(z)$ over $\mathbb Q(x)$ is at most 2. Hence $\mathbb Q(x)=\mathbb Q(\zeta_N)\cap\mathbb R$. For $N=1,2$ both fields are $\mathbb Q$. So $s\in K$, equivalently $x\in K$, if and only if $N\in\mathcal N(K)$. Finally, in a finite set closed under $S_n$ every point has a finite orbit.

*Part 2.* The cyclotomic polynomials are irreducible. So $\mathbb Q(\zeta_N)$ has degree $\varphi(N)$, and for $N\ge3$ the field $\mathbb Q(\zeta_N)\cap\mathbb R$ has degree $\frac{\varphi(N)}2$. For $N\in\mathcal N(K)$ this number divides $d$.

Next, $2\varphi(N)^2\ge N$. Since $\varphi$ is multiplicative, it suffices to look at prime powers with $k\ge1$. For an odd prime $p$ we have $(p-1)^2\ge p$, so $\varphi(p^k)^2=p^{2k-2}(p-1)^2\ge p^{2k-1}\ge p^k$. For $p=2$ we have $\varphi(2^k)^2=2^{2k-2}\ge\frac122^k$. Together with $\varphi(N)\le2d$ this gives $N\le2\varphi(N)^2\le8d^2$.

The number $x$ determines the pair $\lbrace z,z^{-1}\rbrace$, hence $N$ and $a$ modulo $N$ up to sign. So each $N\ge3$ in $\mathcal N(K)$ contributes $\frac{\varphi(N)}2$ points. The levels $N=1$ and $N=2$ contribute one point each.

*Part 3.* For $d=2$ we need the $N$ with $\varphi(N)\in\lbrace2,4\rbrace$. A prime factor $p$ of $N$ satisfies $p-1\mid4$, so $p\in\lbrace2,3,5\rbrace$. If $5\mid N$, then $25\nmid N$ because $\varphi(25)=20$. So $\varphi(N/5)=1$ and $N\in\lbrace5,10\rbrace$. Otherwise $N=2^a3^b$, and $b\le1$ because $\varphi(9)=6$. For $b=1$ this leaves $N\in\lbrace3,6,12\rbrace$ and for $b=0$ it leaves $N\in\lbrace4,8\rbrace$. The levels $1,2,3,4,6$ have $x\in\lbrace2,-2,-1,0,1\rbrace$ and belong to every $K$. The others are

- $N=8$ with $x=\pm\sqrt2$,
- $N=12$ with $x=\pm\sqrt3$,
- $N=5$ with $x\in\lbrace g-1,-g\rbrace$ and $N=10$ with $x\in\lbrace g,1-g\rbrace$.

This gives $5+2$, $5+2$ and $5+4$ points for $\mathbb Q(\sqrt2)$, $\mathbb Q(\sqrt3)$ and $\mathbb Q(\sqrt5)$, and 5 points for all other quadratic fields.

By Part 1, a closed set corresponds to a nonempty union $X$ of classes $\lbrace\pm x\rbrace$ of these points that is closed under $x\mapsto x^2-2$. In every field $0\mapsto-2\mapsto2\mapsto2$ and $\pm1\mapsto-1$. So $0\in X$ implies $\pm2\in X$, and the class $\lbrace\pm1\rbrace$ carries no condition.

- For $\mathbb Q(\sqrt2)$ we have $\pm\sqrt2\mapsto0$. So the classes of $\sqrt2$, 0 and 2 form a chain with 4 closed parts, the empty one included. With the free class $\lbrace\pm1\rbrace$ this gives $4\cdot2-1=7$ sets.
- For $\mathbb Q(\sqrt3)$ we have $\pm\sqrt3\mapsto1$. There are two chains, $\sqrt3,1$ and $0,2$, with 3 closed parts each. This gives $3\cdot3-1=8$ sets.
- For $\mathbb Q(\sqrt5)$ we have $\pm g\mapsto g-1\mapsto-g$ and $1-g\mapsto-g$. So the four golden points occur together or not at all. With the chain $0,2$ and the free class $\lbrace\pm1\rbrace$ this gives $2\cdot3\cdot2-1=11$ sets.
- In all other cases there are $3\cdot2-1=5$ sets. ∎

## 8. Proof of Theorem 5

*Part 1.* Let $q$ be a unit quaternion with reading $s$ and trace $x=2\operatorname{Re}q=2-4s$. From $q+q^{-1}=x$ we get $q^{m+1}=xq^m-q^{m-1}$. So the numbers $2\operatorname{Re}(q^m)$ satisfy the recursion of $C_m(x)$ with the same first two values, and $2\operatorname{Re}(q^m)=C_m(x)$. By Lemma 1(a) the reading of $q^m$ is $\frac{2-C_m(x)}4=S_m(s)$.

*Part 2.* If $q$ has finite order, the readings of $q,q^2,q^4,q^8,\dots$ form a finite set. By Part 1 it is closed under $D$, and it is contained in $\mathbb Q$ if $s$ is rational. By Lemma 3 the reading $s$ is one of the five values.

Conversely, let $x$ be one of $2,1,0,-1,-2$. A unit quaternion with real part 1 or $-1$ is 1 or $-1$. This settles $x=\pm2$. In the other cases $q^2=xq-1$ and $q\ne\pm1$. For $x=0$ we have $q^2=-1$, and the order is 4. For $x=-1$ we have $q^2+q+1=0$, so $q^3=1$, and the order is 3. For $x=1$ the quaternion $-q$ has $x=-1$, so $q^3=-1$ and $q^6=1$. The order divides 6, and it is not 1 or 3 because $q^3\ne1$. It is not 2, because $q^2=1$ means $(q-1)(q+1)=0$ and hence $q=\pm1$. So it is 6. The five examples have the real parts $1,\frac12,0,-\frac12,-1$. ∎

## 9. Which hypotheses are needed

- *Finiteness.* The infinite sets $\mathbb Q$ and $\mathbb Q\cap[0,1]$ are closed under $r$ and $D$. By Lemma 3 the orbit of a rational number outside the five values is infinite under every $S_n$. For example $\frac13\mapsto\frac89\mapsto\frac{32}{81}\mapsto\cdots$ under doubling.
- *The bounds 0 and 1.* They are not assumed. They follow.
- *Complement.* It is not needed to confine $T$ to the five values. It is needed for the uniqueness of the triple, since doubling alone allows two more sets with three elements.
- *Doubling.* Any even number of steps has the same effect on the triple, in every field with $2\ne0$. Over $\mathbb Q$ a number of steps divisible by 3 also excludes the other triple. For $\Sigma=\lbrace5\rbrace$ the set $\lbrace\frac14,\frac12,\frac34\rbrace$ is a second closed triple, and $\lbrace\frac12\rbrace$ alone is closed.
- *Rationality.* For doubling it is not needed for sets with at most three elements. It is needed from four elements on, by Theorem 2, Part 4.

## 10. Literature and what is new

**Classical or known.**

- In the coordinate $x$, the rational points with finite orbit under $x\mapsto x^2-2$ are $0,\pm1,\pm2$. This is I. Niven's theorem on rational cosines of rational multiples of $\pi$ (*Irrational Numbers*, Carus Mathematical Monographs 11, Mathematical Association of America, 1956, Corollary 3.12) together with the elementary first half of Section 7.
- The proof of Lemma 3 for $n=2$ uses the argument of J. Jahnel, *When is the (co)sine of a rational angle equal to a rational number?*, [arXiv:1006.2938](https://arxiv.org/abs/1006.2938), Section 3: under $2\cos2\alpha=(2\cos\alpha)^2-2$ the denominator is squared. Section 5 there lists the quadratic irrational values $2\cos\alpha=\pm\sqrt2,\pm\sqrt3,\frac{\pm1\pm\sqrt5}2$.
- C. Panraksa, D. Samart and S. Sriwongsa, *A dynamical system proof of Niven's theorem and its extensions*, Bulletin of the Australian Mathematical Society 109 (2024), 138–151, [doi:10.1017/S0004972723000448](https://doi.org/10.1017/S0004972723000448), [arXiv:2304.07823](https://arxiv.org/abs/2304.07823), is the closest earlier work. Theorem 5 and Remark 9 there are Theorem 4, Part 1 for number fields and all Chebyshev polynomials. The proof of Corollary 11 there contains the bound $N\le8d^2$. Examples 15 and 16 draw the graph of $x\mapsto x^2-2$ on these points over $\mathbb Q$ and over quadratic fields.
- J. R. Doyle, X. Faber and D. Krumm, *Preperiodic points for quadratic polynomials over quadratic fields*, New York Journal of Mathematics 20 (2014), 507–605, [arXiv:1309.6401](https://arxiv.org/abs/1309.6401). The proof of Proposition 5.3 lists the points of degree at most 2 for $x^2-2$ and gives the graphs with 7, 7, 9 and 5 points for $\mathbb Q(\sqrt2)$, $\mathbb Q(\sqrt3)$, $\mathbb Q(\sqrt5)$ and all other quadratic fields. So the column of points in Theorem 4, Part 3 is theirs.
- That the points with finite orbit under a Chebyshev polynomial are the numbers $\zeta+\zeta^{-1}$ with a root of unity $\zeta$ is standard. See S. Ih and T. J. Tucker, *A finiteness property for preperiodic points of Chebyshev polynomials*, International Journal of Number Theory 6 (2010), 1011–1025, [doi:10.1142/S1793042110003356](https://doi.org/10.1142/S1793042110003356), Proposition 2.2.2 in [arXiv:0805.1554](https://arxiv.org/abs/0805.1554), and Section 6.2 of J. H. Silverman, *The Arithmetic of Dynamical Systems*, Graduate Texts in Mathematics 241, Springer, 2007, [doi:10.1007/978-0-387-69904-2](https://doi.org/10.1007/978-0-387-69904-2).
- The degree $\frac{\varphi(N)}2$ of $2\cos(2\pi a/N)$ is due to D. H. Lehmer, *A note on trigonometric algebraic numbers*, American Mathematical Monthly 40 (1933), 165–166, [doi:10.2307/2301023](https://doi.org/10.2307/2301023). Finiteness of the points of Theorem 4 over a number field is a case of a theorem of D. G. Northcott, *Periodic points on an algebraic variety*, Annals of Mathematics 51 (1950), 167–177, [doi:10.2307/1969504](https://doi.org/10.2307/1969504).
- The recursion for $S_n$ is quoted in the book from J. Cigler and H.-C. Herbig, *Factorization of spread polynomials*, Ars Combinatoria 166 (2026), 3–13, [doi:10.61091/ars166-01](https://doi.org/10.61091/ars166-01).
- The orders 1, 2, 3, 4, 6 in Theorem 5 are the orders of the crystallographic restriction.
- The note on [station loops that close](../ch38-structure-theorems/station-loop-closing-heights.md) uses the same degrees of $\cos(2\pi a/N)$ for a different question, the phase of a loop of measurements.

**In the book.** [Section 30.7](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch30-s07-octant-information-atom-and-taiji-self-similar-sphere.md) uses the five values: a rational squared cosine $r$ of a rational multiple of $\pi$ gives the integer $4r-2$ in $[-2,2]$. [Section 32.5](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s29-constant-free-rational-axiom-omega.md) quotes Niven's theorem and finds the golden two-cycle $\frac{g+1}4\leftrightarrow\frac{2-g}4$ of doubling in the coordinate $\kappa=1-s$. In the coordinate $s$ this is $\frac{3-g}4\leftrightarrow\frac{2+g}4$, and with the complements it is the set in Theorem 2, Part 4(c).

**What the note adds.** The following were not found in the book or in the sources above: the list of closed sets for every set of step numbers with the counts 7, 5, 5, 4, the criterion $\gcd(n,6)>1$ for the uniqueness of the triple, the uniqueness of the triple in every field with $2\ne0$, and the closed sets with four elements in every such field. The numbers of closed sets in Theorem 4, Part 3 can be read off the graphs in the two papers named above. All of this follows quickly from known facts. The search was short, and no claim of priority is made.

**Machine-checked part.** One clause is checked by the Lean kernel. It is Theorem 5, Part 1, stated for the sequence $x_{m+1}=x_mx_{m-1}^{-1}x_m$ of Section 2. The theorem [`normSq_and_chebyshev`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Algebra/Comparison/QuaternionHeapRecurrence.lean#L113) says that for unit quaternions $x_0,x_1$ this sequence satisfies $\langle x_0,x_m\rangle=T_m(\langle x_0,x_1\rangle)$ with the Chebyshev polynomial $T_m$. This is the same statement, because $1-2S_m(s)=T_m(1-2s)$ by Lemma 1(a) and $C_m(2y)=2T_m(y)$. The classification theorems are written proofs. They are not machine-checked in that repository.

## 11. Finite checks

The program [complement-doubling-closed-sets.py](complement-doubling-closed-sets.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/complement-doubling-closed-sets.py
```

It prints one line per check and ends with `52 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 4 seconds of processor time.

All arithmetic is exact and nothing is random. The closed sets are found by going through all candidate subsets, and only then compared with the lists above. The maps $S_n$ are evaluated from their recursion.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | (a), (b) as polynomial identities for $n\le40$, (c) for $n\le20$, (d) for $n\le2000$; $S_n(\sin^2t)=\sin^2(nt)$ at five rational points of the circle for $n\le12$ |
| Lemma 2 | (a) for denominators up to 60 and $\lvert x\rvert\le3$, (b) for denominators up to 30 and $2<\lvert x\rvert\le6$, both for $2\le n\le7$ |
| Lemma 3 | the orbits of 4125 rational numbers under $S_2,\dots,S_7$; exactly the five values have a finite orbit |
| Theorem 1 | all 131071 symmetric nonempty sets of fractions with denominator at most 10; for doubling alone all 524287 nonempty sets of fractions with denominator at most 7 |
| Theorem 2, Parts 1 to 3 | all 14 fields $\mathbb F_p$ with odd $p<50$ and $\mathbb F_9,\mathbb F_{25},\mathbb F_{49}$, for $n=2,4,\dots,12$ in Part 2; all subsets of the fields with at most 13 elements |
| Theorem 2, Part 4 | all symmetric sets with four elements in the 45 fields $\mathbb F_p$ with odd $p<200$ and in $\mathbb F_9,\mathbb F_{25},\mathbb F_{49},\mathbb F_{121}$; the factorizations of the proof; the sets (b), (c) and the pair for $n=4$ in $\mathbb Q(\sqrt3)$ and $\mathbb Q(\sqrt5)$ |
| Theorem 3 | 91 sets $\Sigma$, each with all symmetric sets of fractions with denominator at most 7; all 4095 nonempty $\Sigma\subseteq\lbrace2,\dots,13\rbrace$ with the subsets of the five values |
| Theorem 4 | degrees of the polynomials with roots $2\cos(2\pi a/N)$ and the action of $C_n$ on them for $N\le36$, $n\le7$; $2\varphi(N)^2\ge N$ for $N\le20000$; the levels of degree 1 to 4; for 16 quadratic fields the points $x=(a+b\sqrt m)/c$ with $c\le4$ and $\lvert a\rvert,\lvert b\rvert\le2c$, and all closed sets among the points with finite orbit |
| Theorem 5 | 1019 rational unit quaternions with denominator at most 9 and powers up to 12; 4407 rational real parts |

An orbit is reported as infinite when a numerator or denominator passes $10^{12}$ before a value repeats. By Lemma 3 this verdict is correct for rational numbers. For quadratic fields it is a check in the stated range, and the completeness of the list rests on Section 7.

The checks do not cover the following. The statements for all rational numbers, all sets $\Sigma$, all fields and all quadratic fields rest on the proofs. The irreducibility of the cyclotomic polynomials is used and not tested. In Theorem 5 the program finds no order up to 12 for the other readings, and that there is no finite order at all rests on Lemma 3.
