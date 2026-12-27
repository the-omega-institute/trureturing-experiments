# Best five-bin and six-bin readers for signed contrasts

This note supports the passage "Ordered bins for signed contrasts" in section 30.8.3 of *Geometric Intuition for Quantum Computing*, in particular the two sharp guarantees $8/64$ and $12/64$. The proof is written by hand with a finite integer enumeration. It is not a Lean verification.

## Model

Addresses $w=(a,b,c,d,e,f)$, the gate $H_w$ and the markers $v,Jv$ are as in [the signed-reader note](signed-reader-total-variation.md). The four markers are $(q_0,q_1,-q_0,-q_1)=(-v,Jv,v,-Jv)$. One address is drawn uniformly from the 64 and used in the settings

$$
I=w,\qquad F=(a,-b,-c,d,e,f),\qquad S=(a,b,c,e,d,f).
$$

The three real readings $r_I,r_F,r_S$ carry a common offset and individual errors of absolute value at most $\epsilon<1/20$. The contrast is $z=20(r_F-r_I,r_S-r_I)$. It is free of the offset. Its ideal value depends on the address and the marker and is called a *center*. The errors may be random and may depend on the address and the marker.

A *reader* consists of a continuous function $s:\mathbb R^2\to\mathbb R$ and finitely many cuts. The cuts divide the line into $m$ ordered bins of positive width, numbered from 0. The reader reports the number of the bin containing $s(z)$. Its *guarantee* is the infimum of the total variation between the two label laws, over all pairs of different markers, all $\epsilon<1/20$ and all admissible error laws. An *odd* reader has $s(-z)=-s(z)$, symmetric cuts, and label $m-1-k$ at $-z$ whenever the label at an admissible $z$ is $k$.

**Theorem.** The best guarantee of an odd reader with at most five bins is $8/64$. The best guarantee of any reader with six bins is $12/64$, and no larger number of bins does better. Odd readers attain both values.

## Admissible regions

Put $h(x,y)=\max(\lvert x\rvert,\lvert y\rvert,\lvert x-y\rvert)$. The errors change the contrast by $20(e_F-e_I,e_S-e_I)$. A vector $(x,y)$ arises from errors bounded by $\epsilon$ exactly when the numbers $0,x,y$ can be shifted together into $[-20\epsilon,20\epsilon]$, that is, when $h(x,y)\le40\epsilon$. So over all $\epsilon<1/20$ a center $c$ can produce exactly the points of the open region $B_c=\lbrace z:h(z-c)<2\rbrace$.

The program computes all centers. There are 24, closed under negation, with least mutual $h$-distance 4. The closed regions of two centers touch exactly at distance 4. The graph of touching pairs has eight components: four components

$$
\begin{gathered}
\lbrace(12,-4),(12,0),(16,0),(16,4)\rbrace,\quad\lbrace(12,12),(12,16),(16,12),(16,16)\rbrace,\\
\lbrace(12,-16),(16,-12)\rbrace,\quad\lbrace(12,28),(16,28)\rbrace
\end{gathered}
$$

and their negatives.

An adversary may choose for each center $c$ one label that is attained on $B_c$. Finitely many choices are possible with one common $\epsilon<1/20$. The guarantee is at most the least total variation that results.

## Odd readers with at most five bins

As $s(B_c)$ is an interval, the labels attained on $B_c$ form an integer interval $[l_c,u_c]$. If $c$ and $d$ touch, the closed intervals $s(\bar B_c)$ and $s(\bar B_d)$ have a common point. Then $l_c\le u_d+1$, since otherwise the whole bin $u_d+1$ of positive width would separate them. Call this the contact rule. By oddness the interval of $-c$ is $[m-1-u_c,m-1-l_c]$.

Shrink the intervals on the four listed components to an inclusion-minimal family that still obeys the contact rule. In such a family $u_c=\max(l_c,\max_d(l_d-1))$ over the neighbours $d$ of $c$, because otherwise $u_c$ could be lowered. Also, if $l_c<u_c$, some neighbour has $u_d=l_c-1$, because otherwise $l_c$ could be raised. Let the adversary choose $l_c$ on the listed components and $m-1-l_c$ on their negatives. All these labels are attained.

The program enumerates all vectors $l$ that satisfy the two conditions, component by component, adds the contributions and takes the largest value of the least pairwise total variation. For $m=1,2,3,4,5$ the results are $0,8,4,8,8$ in units of $1/64$. So no odd reader with at most five bins guarantees more than $8/64$.

## Any continuous reader

Consider three centers that touch pairwise. Suppose the sets of labels attained on the three regions were pairwise disjoint. Then the intervals $s(B)$ are disjoint, say $I_1<I_2<I_3$, while their closures meet pairwise. The closures of $I_1$ and $I_3$ share a point $p$, so $I_2=\lbrace p\rbrace$. The bin that contains $p$ has positive width, so it contains all points close to $p$ on at least one side. The interval $I_1$ has points arbitrarily close to $p$ from below and $I_3$ from above. So one of them meets this bin, a contradiction. Hence two of the three centers can produce the same label.

The four triangles

$$
\lbrace(12,-4),(12,0),(16,0)\rbrace,\qquad\lbrace(12,12),(12,16),(16,16)\rbrace
$$

and their negatives are disjoint. The adversary merges one pair in each. Total variation can only decrease when labels are identified, so the result is at most the total variation of the centers themselves with these four pairs merged. In all $3^4=81$ cases the least value over marker pairs is at most $12/64$. This bound does not use the number of bins.

## Readers that attain the bounds

Assign labels to the listed components in the order written above, and $m-1-k$ to the negative of a center with label $k$.

| bins | cuts | labels on the four components | $b$ | tent coefficient |
| ---: | --- | --- | ---: | --- |
| 5 | $-1,-\frac12,\frac12,1$ | $1001$, $0110$, $01$, $01$ | 1 | $+\frac18$ for labels 1, 4, otherwise $-\frac18$ |
| 6 | $-4,-2,0,2,4$ | $1001$, $1110$, $23$, $23$ | 4 | $+\frac12$ for odd labels, $-\frac12$ for even ones |

Let $D$ be the union of the closed regions of the listed centers with label 0 or 1, that is, of all four components for five bins and of the first two for six. With $d$ the $h$-distance to a set and $x_+=\max(x,0)$, put

$$
s(z)=(b-d(z,-D))_+-(b-d(z,D))_++\sum_ct_c\,(2-h(z-c))_+ .
$$

This is continuous. It is odd because the coefficients satisfy $t_{-c}=-t_c$. The program checks that $D$, $-D$ and the regions outside $D\cup-D$ are at $h$-distance at least $b$ from each other. So the first two terms give $-b$ on $D$, $b$ on $-D$ and 0 on the remaining regions. The open regions $B_c$ are disjoint, so on $B_c$ only the tent of $c$ is nonzero, with a value in $(0,2\lvert t_c\rvert]$ in absolute value. Reading off the bins:

- Five bins: on $D$ the value lies in $[-\frac54,-1)$ or $(-1,-\frac34]$, which gives labels 0 and 1. On $-D$ it gives labels 3 and 4.
- Six bins: on $D$ the value lies in $[-5,-4)$ or $(-4,-3]$, labels 0 and 1. On $-D$ it gives 4 and 5. On the other regions it lies in $[-1,0)$ or $(0,1]$, labels 2 and 3.

Thus each center has one fixed label for all $\epsilon<1/20$, and the guarantee is the least total variation of these label counts. It is $8/64$ for five bins and $12/64$ for six. $\square$

At the address $(-1,-1,-1,+1,-1,-1)$ the readings in setting $I$ are $(14,-2,-14,2)/20$ and the centers are $(-12,-16),(16,-12),(12,16),(-16,12)$. The five-bin reader reports $(3,1,1,3)$ and the six-bin reader $(4,3,1,2)$.

## Replay

~~~sh
python3 -B experiments/quantum-geometry/ch30-s08-notes/ordered-bin-readers.py
~~~

Python standard library, integers and fractions, about half a minute, 15 checks.

First posted as a discussion comment on the book repository.
