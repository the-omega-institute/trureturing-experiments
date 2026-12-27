# Dimension of the fair mirror law

This note supports the example "The mirror limit under fair addresses" of Section 39.11.2, in particular the formula for $s$ and the bounds $0.9086987<s<0.9087114$. Program: [mirror-law-dimension.py](mirror-law-dimension.py).

## Definitions

Let $f_0(t)=(1-t)/2$ and $f_1(t)=1/(2-t)$ on $[0,1]$. Let $b_1,b_2,\dots$ be independent fair bits, $F_n=f_{b_1}\circ\cdots\circ f_{b_n}$ and $I_n=F_n([0,1])$. The new map acts innermost. The images of $f_0$ and $f_1$ are $[0,\frac12]$ and $[\frac12,1]$. So the $2^n$ intervals of level $n$ tile $[0,1]$, and $I_{n+1}\subset I_n$. Here $|f_0'|=\frac12$ and $f_1'(t)=(2-t)^{-2}\le1$. Almost surely infinitely many bits are 0. Then $|I_n|\to0$ and the intervals shrink to a point $X$ with a law $\mu$. A point lies in at most two intervals of each level, so $\mu$ has no atoms and every interval of level $n$ has $\mu$-mass $2^{-n}$.

## Theorem

*Let $\lambda=\frac12\log2+\int_0^1\log(2-t)\,d\mu(t)$ and $s=(\log2)/\lambda$. For $\mu$-almost every $x$*

$$
\lim_{r\downarrow0}\frac{\log\mu(B(x,r))}{\log r}=s .
$$

*There is a set of full measure with Hausdorff dimension $s$, and no set of full measure has smaller dimension. Moreover*

$$
0.76278035855478\le\lambda\le0.76279093514141,\qquad0.90869876479517\le s\le0.90871136466234 .
$$

*In particular $s<1$, so $\mu$ gives full mass to a set of length zero.*

### Step 1: distortion

Write $F_n(t)=(at+b)/(\gamma t+\delta)$ and $v=(\gamma+\delta)/\delta$, the ratio of the denominators at $t=1$ and $t=0$. A further digit 0 changes $v$ to $2/(1+v)$ and a digit 1 changes it to $v/(1+v)$. Starting from $v=1$, induction gives $1/(n+1)\le v\le2$. The length of $I_n$ is $|\det|/(\delta(\gamma+\delta))$, so

$$
\frac{|F_n'(t)|}{|I_n|}=\frac v{(1+(v-1)t)^2}.
$$

This is monotone in $t$ with the end values $v$ and $1/v$. So it lies in $[1/(n+1),\,n+1]$ for $n\ge1$.

### Step 2: the length of $I_n$

Let $X_n$ be the point coded by $b_{n+1},b_{n+2},\dots$. Then $X=F_n(X_n)$, $X_n$ has the law $\mu$ and is independent of $b_1,\dots,b_n$. By the chain rule

$$
-\log|F_n'(X_n)|=\sum_{k=1}^ng(b_k,X_k),\qquad g(0,x)=\log2,\quad g(1,x)=2\log(2-x).
$$

The sequence $(b_k,X_k)$ is a factor of the Bernoulli shift, and $g$ is bounded. The ergodic theorem gives $\frac1n\sum g\to\frac12\log2+\frac12\cdot2\int\log(2-x)\,d\mu=\lambda$ almost surely. By Step 1 $-\frac1n\log|I_n|\to\lambda$ as well. Since $\log(2-x)\ge0$, we have $\lambda>0$.

### Step 3: balls and intervals

We have $f_1^n([0,1])=[\frac n{n+1},1]$ and $f_0f_1^n([0,1])=[0,\frac1{2(n+1)}]$. Put $\delta_n=\frac1{2(n+1)}$. The probability that $X_n$ is within $\delta_n$ of $0$ or $1$ is at most $2^{-n-1}+2^{-n}$. These numbers have a finite sum. So almost surely $\delta_n\le X_n\le1-\delta_n$ for all large $n$. By Step 1 the distance of $X$ from the ends of $I_n$ is then at least $a_n=|I_n|/(2(n+1)^2)$. Hence

$$
\mu(B(X,a_n))\le2^{-n}\le\mu(B(X,|I_n|)) .
$$

Both radii decrease in $n$, and $-\frac1n\log$ of both tends to $\lambda$. For $r$ between two consecutive radii monotonicity gives the limit $s$.

For the statement on dimensions, a point $x$ with this limit satisfies $\mu(B(x,r))\le r^{s-\epsilon}$ for small $r$. On a subset of positive measure this holds for all $r<r_0$ with a common $r_0$, and the mass distribution principle gives dimension at least $s-\epsilon$ for every set of full measure. For the upper bound let $\epsilon>0$. By Step 2 almost every point satisfies $|I_n|\le e^{-n(\lambda-\epsilon)}$ for all $n\ge N$ with some $N$. The points that belong to a given $N$ are covered, at every level $n\ge N$, by at most $2^n$ intervals of this length. So they form a set of dimension at most $(\log2)/(\lambda-\epsilon)$. The union over $N$ has full measure and the same bound. The intersection of these unions over a sequence $\epsilon\to0$ has full measure and dimension at most $s$. These are standard arguments (Billingsley's lemma, see K. Falconer, *Techniques in Fractal Geometry*, Proposition 2.3; not checked against the original).

### Step 4: numerical bounds

Let $0=x_0<x_1<\dots<x_{2^m}=1$ be the end points of level $m$. Each interval has mass $2^{-m}$ and $\log(2-t)$ decreases. So

$$
2^{-m}\sum_{i=1}^{2^m}\log(2-x_i)\le\int\log(2-t)\,d\mu\le2^{-m}\sum_{i=0}^{2^m-1}\log(2-x_i).
$$

The two bounds differ by $2^{-m}\log2$. The program uses $m=16$ with exact rational end points and outward rounding of the logarithms. This gives the bounds in the theorem. $\square$

If finitely many digits are first chosen by another rule and the later digits are fair and independent, the limit law on the mirror is a countable mixture of images of $\mu$ under projective maps that are bi-Lipschitz on the mirror arc. Such images have the same dimension $s$.

## What the program checks

It checks the recursion for $v$ and the bounds of Step 1 for all words of length at most 9, the two end intervals of Step 3 for $n<40$, and it carries out Step 4.

First posted as a discussion comment on the book repository.
