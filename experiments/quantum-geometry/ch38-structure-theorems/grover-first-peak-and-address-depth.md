# When the first peak of Grover search equals the depth of the address tree

Grover search looks for one marked item among $N$ items. For $N\ge3$ the probability of a hit rises with every query up to a first peak, and then it falls. For $N=64$ the first peak comes after 6 queries, and 6 is also the number of binary digits in an address of one of 64 items. Is this a coincidence, or does it happen for other sizes too? Among the powers of two it happens exactly once: for $N=2^n$ the first peak is at $n-1$ for $2\le n\le5$, at $n$ for $n=6$, and beyond $n$ for all $n\ge7$. Among all integers $N\ge3$ there are exactly 34 sizes at which the first peak equals the address depth $\lceil\log_2N\rceil$, namely $59,\dots,64$, $80,\dots,104$ and $129,130,131$. The proof locates, for every $k\ge2$, the size $N$ at which the first peak moves from $k-1$ to $k$, with an error below $\frac1{15}$.

## 1. The question

[Section 38.29](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s29-p-vs-np-quotient-homomorphism-3sat-moat-and-three-tier-ladder.md) of *Geometric Intuition for Quantum Computing* compares two ways to reach one of $N=2^n$ items. In the first the address of the item is known, and a walk down a binary tree uses one step per address digit, $n$ steps in all. In the second the address is unknown, and Grover search asks an oracle that recognizes the marked item. The section computes the probability of a hit after $t$ queries by an integer recursion. It finds the first peak at $t=6$ for $N=64$, equal to the depth $n=6$, and at $t=50$ for $N=4096$, far beyond the depth $n=12$. It calls the first agreement a numerical coincidence.

Two examples do not show how rare the agreement is. This note determines all $n$, and more generally all $N$, for which it occurs.

The equality of the two numbers says nothing about the relative power of the two methods, because the tree walk is given the address and the search is not.

## 2. Definitions and results

**The search.** Let $N\ge2$ items be given, one of them marked. The state is a list of $N$ real numbers, the amplitudes, whose squares are the probabilities of the items. At the start every amplitude is $1/\sqrt N$. One step of Grover search uses the oracle once to change the sign of the marked amplitude, and then reflects every amplitude about the mean $\mu$ of all of them, $x\mapsto2\mu-x$.

All unmarked amplitudes stay equal. Write the marked amplitude after $t$ steps as $A_t/N^{t+1/2}$ and each unmarked one as $B_t/N^{t+1/2}$. After the change of sign the mean of $-a$ and $N-1$ copies of $b$ is $(-a+(N-1)b)/N$. So

$$
(A_0,B_0)=(1,1),\qquad A_{t+1}=(N-2)A_t+2(N-1)B_t,\qquad B_{t+1}=-2A_t+(N-2)B_t. \tag{1}
$$

These are integers. The probability of a hit after $t$ steps is $P(t)=A_t^2/N^{2t+1}$. The *first peak* $t^\ast(N)$ is the least $t\ge0$ with $P(t+1)<P(t)$, if such a $t$ exists.

**The depth.** $d(N)=\lceil\log_2N\rceil$ is the least depth of a binary tree with $N$ leaves. For $N=2^n$ it is $n$.

Put

$$
\theta_N=\arcsin\frac1{\sqrt N},\qquad x_N=\frac\pi{4\theta_N},\qquad c_k=\frac1{\sin^2\frac\pi{4k}}\quad(k\ge1).
$$

For $N\ge3$ we have $0<\theta_N<\frac\pi4$, hence $x_N>1$. We write $\theta$ for $\theta_N$ when $N$ is fixed.

**Theorem 1 (closed form).** For all $N\ge2$ and $t\ge0$

$$
A_t=N^{t+\frac12}\sin((2t+1)\theta),\qquad\sqrt{N-1}\,B_t=N^{t+\frac12}\cos((2t+1)\theta).
$$

Hence $A_t^2+(N-1)B_t^2=N^{2t+1}$, $P(t)=\sin^2((2t+1)\theta)$ and

$$
P(t+1)-P(t)=\sin(2\theta)\,\sin(4(t+1)\theta). \tag{2}
$$

For $N=2$ the probability is $\frac12$ for every $t$, and $t^\ast(2)$ does not exist.

**Theorem 2 (first peak).** Let $N\ge3$. Then $x_N$ is not an integer, $t^\ast(N)$ exists, and

$$
t^\ast(N)=\lfloor x_N\rfloor=\Bigl\lfloor\frac\pi{4\arcsin(1/\sqrt N)}\Bigr\rfloor\ge1 .
$$

Moreover $P(0)<P(1)<\dots<P(t^\ast)$, $P(t^\ast+1)<P(t^\ast)$ and $P(t^\ast)>1-\frac1N$. The number $t^\ast$ is also the least $t$ with $P(t+1)\le P(t)$, and it is the integer nearest to $x_N-\frac12$, which is never a tie.

**Theorem 3 (thresholds).**

(a) For $N\ge3$

$$
\frac\pi4\sqrt{N-\tfrac25}<x_N<\frac\pi4\sqrt{N-\tfrac13} .
$$

(b) For $N\ge3$ and $k\ge1$ we have $t^\ast(N)\ge k$ if and only if $N>c_k$. So $t^\ast(N)=k$ if and only if $c_k<N<c_{k+1}$. Here

$$
\frac{16k^2}{\pi^2}+\frac13<c_k<\frac{16k^2}{\pi^2}+\frac25 .
$$

(c) $t^\ast(3)=1$, and $t^\ast(N+1)-t^\ast(N)$ is $0$ or $1$ for every $N\ge3$. Every positive integer is a value of $t^\ast$.

The bounds in (a) are for the real number $x_N$. For $t^\ast(N)$ they give $\lfloor\frac\pi4\sqrt{N-\frac25}\rfloor\le t^\ast(N)\le\lfloor\frac\pi4\sqrt{N-\frac13}\rfloor$. The integer $t^\ast(N)$ itself can be smaller than the lower bound of (a): $t^\ast(3)=1<\frac\pi4\sqrt{2.6}\approx1.27$.

**Theorem 4 (powers of two).** The only $n\ge1$ with $t^\ast(2^n)=n$ is $n=6$. In detail, $t^\ast(2)$ does not exist, $t^\ast(2^n)=n-1$ for $n=2,3,4,5$, $t^\ast(2^6)=6$, and $t^\ast(2^n)\ge n+1$ for $n\ge7$. The difference $t^\ast(2^n)-n$ tends to infinity.

| $n$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $N=2^n$ | 4 | 8 | 16 | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 |
| $t^\ast(N)$ | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 17 | 25 | 35 | 50 |

**Theorem 5 (all sizes).** Let $N\ge3$.

- $t^\ast(N)<d(N)$ if and only if $3\le N\le58$ or $65\le N\le79$.
- $t^\ast(N)=d(N)$ if and only if $59\le N\le64$, $80\le N\le104$ or $129\le N\le131$. These are $6+25+3=34$ integers, and $64$ is the only power of two among them.
- $t^\ast(N)>d(N)$ if and only if $105\le N\le128$ or $N\ge132$.

**Theorem 6 (certain hit).** Let $N\ge3$ and $t\ge0$. Then $P(t)=1$ if and only if $B_t=0$, and this happens if and only if $N=4$ and $t\equiv1\pmod3$.

**Why 64.** By Theorem 3 the first peak is 6 exactly for $N=59,\dots,79$. The depth is 6 exactly for $N=33,\dots,64$. The two ranges share $59,\dots,64$, and 64 is the last member of the second. For 32 items the first peak is still behind the depth, $4<5$, and for 128 items it is already ahead, $8>7$. From one power of two to the next the depth grows by 1 and the position of the peak by a factor of about $\sqrt2$, so they never meet again.

## 3. Closed form

*Proof of Theorem 1.* Let $a_t=A_t/N^{t+1/2}$ and $b_t=\sqrt{N-1}\thinspace B_t/N^{t+1/2}$. Since $\sin\theta=1/\sqrt N$ and $\cos\theta=\sqrt{(N-1)/N}$, we have

$$
\cos2\theta=1-2\sin^2\theta=\frac{N-2}N,\qquad\sin2\theta=\frac{2\sqrt{N-1}}N .
$$

Divide the two equations (1) by $N^{t+3/2}$ and multiply the second one by $\sqrt{N-1}$. This gives

$$
a_{t+1}=a_t\cos2\theta+b_t\sin2\theta,\qquad b_{t+1}=b_t\cos2\theta-a_t\sin2\theta .
$$

At the start $a_0=\sin\theta$ and $b_0=\cos\theta$. If $a_t=\sin\varphi$ and $b_t=\cos\varphi$ with $\varphi=(2t+1)\theta$, the addition formulas give $a_{t+1}=\sin(\varphi+2\theta)$ and $b_{t+1}=\cos(\varphi+2\theta)$, and $\varphi+2\theta=(2t+3)\theta$. This proves the closed form by induction. The conservation law is $\sin^2+\cos^2=1$, and $P(t)=a_t^2$. Formula (2) follows from $\sin^2x-\sin^2y=\sin(x+y)\sin(x-y)$ with $x=(2t+3)\theta$ and $y=(2t+1)\theta$. For $N=2$ we have $\theta=\frac\pi4$, and $\sin^2((2t+1)\frac\pi4)=\frac12$ for every $t$. ∎

So the point $(b_t,a_t)$ of the unit circle has the angle $(2t+1)\theta$, and each step turns it by $2\theta$. The first peak is the step that lands closest to a quarter turn on the first pass.

For $N\ge3$ we have $0<2\theta<\frac\pi2$ and $\sin2\theta>0$. By (2) the sign of $P(t+1)-P(t)$ is the sign of $\sin(4(t+1)\theta)$.

## 4. Why there is no tie

A tie $P(t+1)=P(t)$ at the top would occur if $4(t+1)\theta=\pi$, that is, if $x_N$ were an integer. An arithmetic argument excludes this.

**Lemma A.** (a) If $x$ is a rational multiple of $\pi$ and $2\cos x$ is rational, then $2\cos x$ is an integer.

(b) Let $N\ge3$. Then $\theta_N/\pi$ is rational only for $N=4$, where $\theta_4=\frac\pi6$.

(c) For $N\ge3$ the number $x_N$ is not an integer.

*Proof.* (a) Write $x=2\pi p/q$ with integers $p$ and $q\ge1$. Define polynomials by $D_0=2$, $D_1=y$ and $D_{m+1}=yD_m-D_{m-1}$. They have integer coefficients, and for $m\ge1$ the polynomial $D_m$ is monic of degree $m$. From $2\cos((m+1)x)+2\cos((m-1)x)=2\cos x\cdot2\cos(mx)$ we get $D_m(2\cos x)=2\cos(mx)$ by induction. So $2\cos x$ is a root of $D_q(y)-2$, because $\cos(qx)=\cos(2\pi p)=1$. This polynomial is monic of degree $q\ge1$ with integer coefficients. A rational root $r/s$ of it in lowest terms, $s\ge1$, satisfies $r^q=s\cdot(\text{integer})$. Hence $s$ divides $r^q$, and $s=1$ because $r$ and $s$ are coprime.

(b) We have $2\cos2\theta=2-\frac4N$. If $\theta/\pi$ is rational, then $\frac4N$ is an integer by (a), and $N\ge3$ leaves $N=4$. There $\sin\theta=\frac12$.

(c) If $x_N=k$ were an integer, then $\theta_N/\pi=\frac1{4k}$ would be rational. By (b) this means $N=4$, but $x_4=\frac32$. ∎

*Proof of Theorem 2.* Let $K=\lfloor x_N\rfloor$. Then $K\ge1$ because $x_N>1$, and $K<x_N<K+1$ by Lemma A(c).

For $1\le m\le K$ we have $0<4m\theta<4x_N\theta=\pi$. So $\sin(4m\theta)>0$, and (2) with $m=t+1$ gives $P(t+1)>P(t)$ for $0\le t\le K-1$. For $m=K+1$ we have $4m\theta>\pi$ and $4m\theta=4K\theta+4\theta<\pi+\pi$, because $\theta<\frac\pi4$. So $\sin(4m\theta)<0$ and $P(K+1)<P(K)$. This proves $t^\ast(N)=K$ and the strict rise before it. Since no equality occurs before $K$, the least $t$ with $P(t+1)\le P(t)$ is also $K$.

The number $x_N-\frac12$ differs from $K$ by less than $\frac12$, so $K$ is its only nearest integer. Multiplying $K<x_N<K+1$ by $2\theta$ gives $2K\theta<\frac\pi2<2K\theta+2\theta$. So $\delta=(2K+1)\theta-\frac\pi2$ satisfies $\lvert\delta\rvert<\theta$, and

$$
P(K)=\sin^2\Bigl(\frac\pi2+\delta\Bigr)=\cos^2\delta>\cos^2\theta=1-\frac1N .
$$

∎

## 5. Thresholds

**Lemma B.** For $x>0$ with $x^2<\frac{12}{19}$

$$
\frac1{x^2}+\frac13<\frac1{\sin^2x}<\frac1{x^2}+\frac25 .
$$

*Proof.* Put $u=x^2$. For the upper bound use $\sin x>x-\frac{x^3}6>0$, which gives $\sin^2x>u(1-\frac u6)^2$. Next

$$
\Bigl(1+\frac{2u}5\Bigr)\Bigl(1-\frac u6\Bigr)^2=1+\frac u{15}-\frac{19u^2}{180}+\frac{u^3}{90}>1,
$$

because $\frac{19u}{180}<\frac1{15}$ for $u<\frac{12}{19}$. So $\sin^2x\thinspace (1+\frac{2u}5)>u$. Dividing by $u\sin^2x$ gives the upper bound.

For the lower bound use $\cos y\ge1-\frac{y^2}2+\frac{y^4}{24}-\frac{y^6}{720}$ with $y=2x$. It gives $\sin^2x=\frac12(1-\cos2x)\le u\bigl(1-\frac u3+\frac{2u^2}{45}\bigr)$. Next

$$
\Bigl(1+\frac u3\Bigr)\Bigl(1-\frac u3+\frac{2u^2}{45}\Bigr)=1-\frac{u^2}{15}+\frac{2u^3}{135}<1,
$$

because $u<\frac92$. So $\sin^2x\thinspace (1+\frac u3)<u$, and dividing by $u\sin^2x$ gives the lower bound. ∎

*Proof of Theorem 3.* (a) Take $x=\theta_N$. Then $1/\sin^2x=N$. Since $\theta<\tan\theta=1/\sqrt{N-1}$, we have $x^2<\frac1{N-1}\le\frac12<\frac{12}{19}$. Lemma B gives $N-\frac25<1/\theta^2<N-\frac13$. Take square roots and multiply by $\frac\pi4$.

(b) By Theorem 2, $t^\ast(N)\ge k$ if and only if $x_N\ge k$, and equality is impossible by Lemma A(c). So the condition is $\theta_N<\frac\pi{4k}$. Both angles lie in $(0,\frac\pi4]$, where the sine is positive and strictly increasing. So the condition is $\frac1{\sqrt N}<\sin\frac\pi{4k}$, that is, $N>c_k$. Hence $t^\ast(N)=k$ if and only if $c_k<N\le c_{k+1}$. Here $N=c_{k+1}$ is impossible, because it would give $\theta_N=\frac\pi{4(k+1)}$ and $x_N=k+1$. For the bounds on $c_k$ take $x=\frac\pi{4k}$ in Lemma B. The condition holds, because $x^2\le\frac{\pi^2}{16}<\frac{12}{19}$ follows from $\pi^2<10$.

(c) By (b) with $c_1=2$ and $c_2>4$, $t^\ast(3)=1$. The angle $\theta_N$ decreases when $N$ increases, so $x_N$ increases, and $t^\ast(N)$ does not decrease. From (a) we have $\frac\pi4\sqrt{N-1}<x_N<\frac\pi4\sqrt N$. Hence

$$
x_{N+1}-x_N<\frac\pi4\bigl(\sqrt{N+1}-\sqrt{N-1}\bigr)=\frac\pi{2(\sqrt{N+1}+\sqrt{N-1})}\le\frac\pi{2(2+\sqrt2)}<1 .
$$

The integer part of a number that grows by less than $1$ grows by at most $1$. Finally $t^\ast(N)\to\infty$ by (a), so every positive integer is reached. ∎

The constant $\frac13$ cannot be replaced by a larger one, because $\frac1{\sin^2x}-\frac1{x^2}\to\frac13$ as $x\to0$.

**Table 1.** With $3.14<\pi<3.1416$ we have $9.8596<\pi^2<9.8697$. Theorem 3(b) then gives the following bounds, rounded outwards.

| $k$ | $c_k$ lies between | $c_k$ to two decimals | least $N$ with $t^\ast(N)\ge k$ |
| ---: | ---: | ---: | ---: |
| 2 | 6.81 and 6.90 | 6.83 | 7 |
| 3 | 14.92 and 15.01 | 14.93 | 15 |
| 4 | 26.27 and 26.37 | 26.27 | 27 |
| 5 | 40.86 and 40.97 | 40.86 | 41 |
| 6 | 58.69 and 58.83 | 58.70 | 59 |
| 7 | 79.76 and 79.92 | 79.77 | 80 |
| 8 | 104.08 and 104.26 | 104.09 | 105 |
| 9 | 131.64 and 131.85 | 131.65 | 132 |

For $k=3$ the bounds do not decide on which side of 15 the threshold lies. The exact value $c_3=8+4\sqrt3=8+\sqrt{48}<15$ does. Theorems 4 and 5 do not need this case, and the third column is for orientation only.

## 6. Comparison with the depth

*Proof of Theorem 5.* We use Theorem 3(b), Table 1 and the fact that $t^\ast$ does not decrease. The integers with $d(N)=d$ are $2^{d-1}+1,\dots,2^d$.

| $d$ | $N$ | $t^\ast(N)$ | comparison |
| ---: | --- | --- | --- |
| 2 | 3, 4 | $1$, because $N\le4<c_2$ | $t^\ast<d$ |
| 3 | 5 to 8 | at most 2, because $N\le8<c_3$ | $t^\ast<d$ |
| 4 | 9 to 16 | at most 3, because $N\le16<c_4$ | $t^\ast<d$ |
| 5 | 17 to 32 | at most 4, because $N\le32<c_5$ | $t^\ast<d$ |
| 6 | 33 to 58 | at most 5, because $N\le58<c_6$ | $t^\ast<d$ |
| 6 | 59 to 64 | 6, because $c_6<59$ and $64<c_7$ | $t^\ast=d$ |
| 7 | 65 to 79 | 6, because $c_6<65$ and $79<c_7$ | $t^\ast<d$ |
| 7 | 80 to 104 | 7, because $c_7<80$ and $104<c_8$ | $t^\ast=d$ |
| 7 | 105 to 128 | at least 8, because $c_8<105$ | $t^\ast>d$ |
| 8 | 129 to 131 | 8, because $c_8<129$ and $131<c_9$ | $t^\ast=d$ |
| 8 | 132 to 256 | at least 9, because $c_9<132$ | $t^\ast>d$ |

Now let $d\ge9$. Then $N\ge2^{d-1}+1$, and Theorem 3(a) gives $x_N>\frac\pi4\sqrt{N-1}\ge g(d)$ with $g(d)=\frac\pi42^{(d-1)/2}$. We claim $g(d)\ge d+1$ for all $d\ge9$. For $d=9$ we have $g(9)=4\pi>12>10$. If $g(d)\ge d+1$, then $g(d+1)=\sqrt2\thinspace g(d)\ge\sqrt2(d+1)>d+2$, because $2(d+1)^2-(d+2)^2=d^2-2>0$. So $x_N>d+1$ and $t^\ast(N)=\lfloor x_N\rfloor\ge d+1$. ∎

*Proof of Theorem 4.* By Theorem 1, $t^\ast(2)$ does not exist. Table 1 gives $c_1=2<4<c_2<8<c_3<16<c_4<32<c_5$ and $c_6<64<c_7$. So $t^\ast(4),t^\ast(8),t^\ast(16),t^\ast(32),t^\ast(64)$ are $1,2,3,4,6$. For $n\ge7$ the size $2^n$ is $128$ or at least $132$, and Theorem 5 gives $t^\ast(2^n)>d(2^n)=n$. Finally $t^\ast(2^n)>x_{2^n}-1>\frac\pi4\sqrt{2^n-1}-1$, and the right side minus $n$ tends to infinity. ∎

## 7. Certain hits, and two remarks

*Proof of Theorem 6.* By the conservation law $P(t)=1$ is equivalent to $B_t=0$, because $N-1>0$. By Theorem 1, $P(t)=1$ if and only if $(2t+1)\theta=\frac\pi2+j\pi$ for some integer $j$. Then $\theta/\pi$ is rational, and Lemma A(b) gives $N=4$ and $\theta=\frac\pi6$. For $N=4$ the condition is $2t+1=3+6j$, that is, $t\equiv1\pmod3$. ∎

For $N=4$ the probabilities repeat with period 3 as $\frac14,1,\frac14$. So a certain hit also occurs after $4,7,10,\dots$ steps, for example $A_4=512$ and $A_4^2=4^9$.

**Remark 1 (the usual estimate $\frac\pi4\sqrt N$).** Since $0<\frac\pi4\sqrt N-x_N<1$ by Theorem 3(a), the integer $\lfloor\frac\pi4\sqrt N\rfloor$ equals $t^\ast(N)$ or $t^\ast(N)+1$. It is too large exactly when $\frac{16k^2}{\pi^2}\le N<c_k$ for some integer $k\ge1$. Indeed this says $x_N<k\le\frac\pi4\sqrt N$. These intervals are shorter than $\frac25$, so each contains at most one integer. By Table 1 and $9.8596<\pi^2<9.8697$ the intervals for $k=2,3,5,6,7$ contain none. They lie inside $[6.48,6.90]$, $[14.59,14.94]$ (with the exact $c_3$), $[40.52,40.97]$, $[58.36,58.83]$ and $[79.43,79.92]$. For $k=1$ the interval ends at $c_1=2$. For $k=4$ the interval contains 26, because $\frac{256}{\pi^2}<25.97$ and $c_4>26.27$. For $k=8$ it contains 104, because $\frac{1024}{\pi^2}<103.86$ and $c_8>104.08$. So the estimate is too large by one for the first time at $N=26$ and next at $N=104$.

In the long run this happens for one third of all $k$. The interval for $k$ starts at $\frac{16}{\pi^2}k^2$, which is not an integer because $\pi^2$ is irrational. So it contains an integer exactly when the distance from its start to the next integer is less than its length. This length tends to $\frac13$ by the limit stated after the proof of Theorem 3. The numbers $\frac{16}{\pi^2}k^2$ are uniformly distributed modulo 1 by a theorem of Weyl, again because $\pi^2$ is irrational. So the distance is less than the length for one third of all $k$ in the limit. The intervals that start below $X$ are those with $k<\frac\pi4\sqrt X$. Hence the number of $N\le X$ at which the estimate is too large grows like $\frac\pi{12}\sqrt X$.

**Remark 2 (first peak and largest value).** For $N\ge3$, $N\ne4$, the first peak is not the largest value of $P$. By Lemma A(b) the number $\theta/\pi$ is irrational. So the multiples $(2t+1)\theta$ are dense modulo $\pi$ by Kronecker's theorem, and $P(t)$ comes as close to $1$ as one likes. But $P(t^\ast)<1$ by Theorem 6. So some later step does better. For $N=64$ this first happens at $t=31$. The first peak is the best value among the steps $0,\dots,t^\ast+1$, and it is what the book means by $t^\ast$.

## 8. Literature and what is new

- Grover search is due to L. K. Grover, *A fast quantum mechanical algorithm for database search*, Proceedings of the 28th Annual ACM Symposium on Theory of Computing (1996), 212–219, [doi:10.1145/237814.237866](https://doi.org/10.1145/237814.237866).
- The recursion (1), divided by powers of $N$, the closed form of Theorem 1, the number of steps $\lfloor\pi/4\theta\rfloor$ and the bound $1/N$ for the probability of failure after that many steps are in sections 2 and 3 of M. Boyer, G. Brassard, P. Høyer and A. Tapp, *Tight bounds on quantum searching*, Fortschritte der Physik 46 (1998), 493–505, [arXiv:quant-ph/9605034](https://arxiv.org/abs/quant-ph/9605034). The bound there is not strict.
- That a hit is certain only for one marked item out of four is Main Theorem 1 of Z. Diao, *Exactness of the original Grover search algorithm*, Physical Review A 82 (2010), 044301, [doi:10.1103/PhysRevA.82.044301](https://doi.org/10.1103/PhysRevA.82.044301), [arXiv:1010.3652](https://arxiv.org/abs/1010.3652). It also covers several marked items. The proof uses the argument of Lemma A. That argument is classical, see I. Niven, *Irrational Numbers*, Carus Mathematical Monographs 11, 1956, Corollary 3.12.
- The uniform distribution used in Remark 1 is due to H. Weyl, *Über die Gleichverteilung von Zahlen mod. Eins*, Mathematische Annalen 77 (1916), 313–352, [doi:10.1007/BF01475864](https://doi.org/10.1007/BF01475864).
- [Section 15.1](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch15-s01-grover-invariant-plane.md) of the book contains Theorem 2 for all $N\ge3$. It excludes ties by a different argument, about the denominators of the amplitudes. It also has the bounds $\frac\pi4\sqrt{N-1}<x_N<\frac\pi4\sqrt N$, the first sentence of Remark 1 and its first case $N=26$, and the comparison $P(6)<P(31)$ for $N=64$ used in Remark 2.
- The rotation is checked in Lean in an operator form: [`uniform_operator_rotation`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Recovery/CoherentUniformAmplification.lean#L214). Applied to the uniform state, with the projection to the marked item and $p=\frac1N$, it says that the state after $t$ steps is $\sin((2t+1)\theta)$ times the marked state plus $\cos((2t+1)\theta)$ times the uniform superposition of the others. This is the closed form of Theorem 1 for amplitudes. That module does not treat the first peak.
- Parts of Theorem 2 for $N=2^n$ are reported as checked in the proof assistant HOL Light by H. Sun, Z. Shi, S. Chen, G. Wang, X. Li, Y. Guan, Q. Zhang and Z. Shao, *Formal Modeling and Verification of Grover's Algorithm* (2026), [arXiv:2601.02435](https://arxiv.org/abs/2601.02435). They are the closed form for $P(t)$, its rise for $t\ge1$ below $x_N-\frac12$ and its fall above it on the first pass, and the statement that the best step with $(2t+1)\theta\le\pi$ is $\lfloor x_N-\frac12\rfloor$ or $\lfloor x_N-\frac12\rfloor+1$. Which of the two it is, the absence of ties and Theorems 3 to 6 are not among them, and we know of no formal proof of these.
- The note on [station loops](station-loop-closing-heights.md) asks the same question as Lemma A, whether an angle is a rational multiple of $\pi$, for the phase of a closed chain of states. It needs cyclotomic fields. Here the cosine is rational, and polynomials with integer coefficients are enough.

Added here are the thresholds $c_k$ with the constants $\frac13$ and $\frac25$ (Theorem 3), the answer for powers of two (Theorem 4), the comparison with $\lceil\log_2N\rceil$ for all $N$ (Theorem 5), the explicit residue class of $t$ in Theorem 6, and the case $N=104$ and the frequency in Remark 1. All of this follows from the known closed form by elementary estimates. A short search found no source that states it, and no claim of priority is made.

## 9. Finite checks

The program [grover-first-peak-and-address-depth.py](grover-first-peak-and-address-depth.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/grover-first-peak-and-address-depth.py
```

It prints one line per check and ends with `28 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

The values of $t^\ast(N)$ are computed from the recursion (1) in integers: $P(t+1)<P(t)$ means $A_{t+1}^2<N^2A_t^2$. Statements that contain $\pi$, sines or arcsines are decided with a lower and an upper bound, computed in integer arithmetic with 240 binary digits after the point and rounded outwards. No floating point numbers are used.

| Statement | Range checked |
| --- | --- |
| Definition of the search and recursion (1) | all $N$ amplitudes, $N=2,\dots,33$, $t\le24$ |
| Theorem 1 | conservation law in the same range; $P(t)=\frac12$ for $N=2$, $t<200$ |
| Theorem 2 | strict rise, $P(t^\ast)>1-\frac1N$ and $t^\ast<x_N<t^\ast+1$ for all $N=3,\dots,20000$ |
| Theorem 3(a), (c) | all $N\le20000$ |
| Theorem 3(b) | bounds on $c_k$ for $k\le1000$; least $N$ with $t^\ast(N)\ge k$ for $k\le400$, that is, $N$ up to 259383 |
| Lemma A | $\cos(2q\theta_N)=1$ only for $N=4$ and $6\mid q$, for $N\le120$ and $q\le240$ |
| Lemma B, Table 1 | the two product formulas; the table from $9.8596<\pi^2<9.8697$ |
| Theorem 4 | $n=2,\dots,22$; the last value is $t^\ast(2^{22})=1608$ |
| Theorem 5 | all $N\le20000$ |
| Theorem 6 | $N=3,\dots,400$, $t<100$ |
| Remark 1 | all $N\le20000$; the estimate is too large for 35 of them, and $\frac\pi{12}\sqrt{20000}\approx37$ |
| Remark 2 | $N=64$: $P(t)\le P(6)$ for $t\le30$ and $P(31)>P(6)$ |
| Numbers of section 38.29 | $P(6)=133988401^2/2^{54}$ for $N=64$; $t^\ast=50$, $P(12)<0.15$ and $P(50)>0.9999$ for $N=4096$ |

The theorems do not depend on these computations. The only numerical facts used in the proofs are $3.14<\pi<3.1416$ and the comparisons in Table 1 and section 6, which can be checked by hand. The computation alone supports the entries of the table in section 2 for $n\ge8$, the first step $t=31$ in Remark 2 and the count 35. The checks cover finite ranges of $N$ and $t$ only. That no further equality occurs for $N>20000$, and that no $n>22$ gives $t^\ast(2^n)=n$, rests on the induction in section 6. The frequency in Remark 1 is an asymptotic statement and is not tested beyond the count for $N\le20000$.
