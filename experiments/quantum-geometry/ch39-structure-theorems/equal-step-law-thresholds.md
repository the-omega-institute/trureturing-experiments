# How far the equal-step law reaches

A point runs along a great circle through a total angle $\Theta$ in $N$ steps. A step of angle $x$ costs $1-\cos x$. Equal steps are the cheapest choice as long as $\Theta<\pi$. What happens beyond $\pi$? This note gives all cheapest choices for every $N$ and every $\Theta$, in two versions. If no step may exceed a half-turn, equal steps stay optimal up to a threshold $\Theta_N$ that is larger than $\pi$ for $N\ge3$. Then half-turns enter one at a time. Equal steps of size at most $c^\ast=46.4365\ldots^\circ$ are optimal for every $N$, and equal steps of any larger size below a half-turn lose for all large $N$. The right angle, up to which the cost of a single step is convex, is not the limit. If steps may be arbitrarily large, the first competitor is a single jump, and equal steps win below $2\pi$ exactly up to a second threshold $\Theta^U_N$ that tends to $2\pi$. In both versions $\pi$ is the true limit only for $N=2$.

## 1. The question

Three sections of *Geometric Intuition for Quantum Computing* use the same law. [Section 37.2.2](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s23-least-action-geodesics-and-cosmos-ai-isomorphism.md), item 3, minimises $\sum_t(1-\cos\Delta\theta_t)$ over nonnegative steps with $\sum_t\Delta\theta_t=\Theta\in(0,\pi)$ and finds that the uniform cadence $\Delta\theta_t=\Theta/N$ is the only minimiser. It compares this with a run of idle steps followed by one large jump. [Section 39.8.1.1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s38-omega-math-recompilation-and-self-referential-atlas-closure.md), item 1, repeats the law for $\Theta<\pi$. [Section 39.9.1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s39-positivity-as-convexity-and-base64-klein-synthesis.md), item 1, adds that the cost of one step is convex exactly for steps of at most a right angle.

The proof on these pages replaces two unequal steps by two equal ones. This helps only if the two steps have sum below $\pi$, so the proof stops at $\Theta=\pi$. Three questions remain.

1. Is $\pi$ the true limit of the law, and what is the cheapest choice beyond the limit?
2. The cost is convex up to $90^\circ$ per step. Are equal steps of at most $90^\circ$ always optimal, however many there are?
3. When does the single jump win?

The angle $\Delta\theta$ is twice the angle between the two rays that are compared. The angle between two rays is at most a right angle, so a step is at most $\pi$. A step of $\pi$ means that the two rays are orthogonal. Section 37.2.1 likewise defines the step angle with values in $[0,\pi]$. The minimisation in Section 37.2.2, item 3, prescribes only $\Delta\theta_t\ge0$ and the total. For $\Theta<\pi$ this makes no difference. For larger totals one may also read the steps as lengths of arcs along the circle, and then nothing but the total bounds them. So we treat both models.

## 2. Definitions

Let $N\ge2$ and

$$
f(x)=1-\cos x=2\sin^2\frac x2,\qquad F(x)=\sum_{t=1}^Nf(x_t)\qquad(x\in\mathbb R^N).
$$

For $\Theta\ge0$ let $\Sigma_N(\Theta)$ be the set of all $x\in\mathbb R^N$ with $x_t\ge0$ and $\sum_tx_t=\Theta$.

- The **uncapped model** minimises $F$ on $\Sigma_N(\Theta)$, for $\Theta\ge0$.
- The **capped model** minimises $F$ on $X_N(\Theta)=\Sigma_N(\Theta)\cap[0,\pi]^N$, for $0\le\Theta\le N\pi$.

Both sets are compact and not empty, so minimisers exist. The *equal split* is the point with $x_t=\Theta/N$ for all $t$. We write $(a^k,b^{N-k})$ for a point with $k$ coordinates $a$ and $N-k$ coordinates $b$. An *order* of a point is a point with the same coordinates in some order. A coordinate $\pi$ is called a *half-turn*.

**Capped thresholds.** For $n\ge2$ and $\pi\le s\le n\pi$ let

$$
D_n(s)=2+(n-1)\thinspace f\Bigl(\frac{s-\pi}{n-1}\Bigr)-n\thinspace f\Bigl(\frac sn\Bigr). \tag{1}
$$

This is the cost of one half-turn and $n-1$ equal steps, minus the cost of $n$ equal steps, at the same total $s$. Let $\Theta_2=\pi$. For $n\ge3$ let $\Theta_n$ be the zero of $D_n$ in $(\pi,n\pi)$. By Lemma 4 there is exactly one, and it lies below $n\pi/2$. For $1\le k\le N-1$ let

$$
\tau_k=(k-1)\pi+\Theta_{N-k+1},\qquad\tau_N=N\pi .
$$

**The constant.** Let $w^\ast$ be the solution of $\tan w=2w$ in $(0,\frac\pi2)$ and $c^\ast=\pi-2w^\ast$. By Lemma 5, $c^\ast$ is the only solution of $(\pi-c)\tan\frac c2=1$ in $(0,\pi)$. Numerically

$$
w^\ast=1.1655611852\ldots,\qquad c^\ast=0.8104702831\ldots=46.43652\ldots^\circ .
$$

**Uncapped thresholds.** For $\Theta\ge0$ let $J=\lfloor\Theta/2\pi\rfloor$ be the number of full turns, $\alpha=\Theta-2\pi J\in[0,2\pi)$ and $\beta=2\pi-\alpha$. For $N\ge3$ and $0\le J\le N-2$ let $\alpha_{N,J}$ be the solution in $(\pi,2\pi)$ of

$$
N f\Bigl(\frac\alpha N\Bigr)=(J+1)\thinspace f\Bigl(\frac{2\pi-\alpha}{J+1}\Bigr), \tag{2}
$$

which exists and is unique by Section 9. Let $\alpha_{2,0}=\pi$ and $\Theta^U_N=\alpha_{N,0}$. So $\Theta^U_2=\pi$, and for $N\ge3$ the number $\Theta^U_N$ is the solution of $Nf(\Theta/N)=f(\Theta)$ in $(\pi,2\pi)$.

## 3. Results

A number after a point names a part: Theorem 1.3 is part 3 of Theorem 1.

**Theorem 1 (capped model, all minimisers).** We have $\pi\le\tau_1=\Theta_N<\tau_2<\dots<\tau_{N-1}=(N-1)\pi<\tau_N=N\pi$. For $0\le j\le N-1$ and $j\pi\le\Theta\le N\pi$ let $c_j(\Theta)=(\pi^j,y^{N-j})$ with $y=\frac{\Theta-j\pi}{N-j}$.

1. For $0\le\Theta<\tau_1$ the equal split $c_0(\Theta)$ is the only minimiser.
2. For $\tau_j<\Theta<\tau_{j+1}$ with $1\le j\le N-1$ the minimisers are exactly the $\binom Nj$ orders of $c_j(\Theta)$.
3. At $\Theta=\tau_j$ with $1\le j\le N-2$ the minimisers are exactly the orders of $c_{j-1}(\tau_j)$ and of $c_j(\tau_j)$.
4. At $\Theta=(N-1)\pi$ the minimisers are exactly the orders of $(\pi^{N-2},a,\pi-a)$ with $0\le a\le\pi$. At $\Theta=N\pi$ the only point is $(\pi^N)$.

So with growing $\Theta$ one half-turn after the other appears, and all other steps are equal. Unequal steps below $\pi$ occur only at the single total $(N-1)\pi$.

**Corollary 2 (equal steps, capped model).**

1. The equal split is the only minimiser if and only if $\Theta<\Theta_N$ or $\Theta=N\pi$. It is a minimiser if and only if $\Theta\le\Theta_N$ or $\Theta=N\pi$. For $\Theta>\Theta_N$ every minimiser contains a half-turn.
2. Let $0<c<\pi$. Equal steps of size $c$ are the only minimiser for the total $Nc$ if and only if $c<\Theta_N/N$, and they are a minimiser if and only if $c\le\Theta_N/N$. By Theorem 3 the numbers $\Theta_N/N$ decrease strictly from $\frac\pi2$ to $c^\ast$. Hence:
   - for $c\le c^\ast$ equal steps are the only minimiser for every $N$;
   - for $c^\ast<c<\frac\pi2$ they are the only minimiser exactly for $N<N_0(c)$, where $N_0(c)=\min\lbrace N:\Theta_N/N\le c\rbrace\ge3$, and they are not a minimiser for $N>N_0(c)$;
   - for $c=\frac\pi2$ they are a minimiser only for $N=2$, and not the only one;
   - for $\frac\pi2<c<\pi$ they are never a minimiser.

**Theorem 3 (size of the capped thresholds).**

1. $c^\ast n<\Theta_n<c^\ast n+2w^\ast$ for all $n\ge2$, and $\pi<\Theta_n<n\frac\pi2$ for $n\ge3$.
2. $\Theta_n/n$ decreases strictly for $n\ge2$ and tends to $c^\ast$. The gaps satisfy $\tau_{k+1}-\tau_k>\frac\pi2$.
3. As $n\to\infty$,

$$
\Theta_n=c^\ast n+w^\ast+\frac\kappa n+O\Bigl(\frac1{n^2}\Bigr),\qquad \kappa=\frac{w^\ast}4+\frac{2(w^\ast)^3}{3\bigl(4(w^\ast)^2-1\bigr)}=0.529460\ldots
$$

4. Let $c^\ast N\le\Theta\le N\pi$ and $q=\frac{\Theta-c^\ast N}{\pi-c^\ast}$. For every minimiser of the capped model the number of half-turns differs from $q$ by less than 1. If $q$ is an integer, the minimisers are exactly the orders of $(\pi^q,(c^\ast)^{N-q})$.

**Theorem 4 (uncapped model, all minimisers).** Let $n=\min(J+1,N)$. The *forward set* is

$$
\mathcal F(\Theta)=\Bigl\lbrace x:\ x_t=\frac\alpha N+2\pi k_t,\ k_t\in\mathbb Z_{\ge0},\ \sum_tk_t=J\Bigr\rbrace .
$$

The *backward set* $\mathcal B(\Theta)$ consists of the orders of $\bigl((\frac\Theta{J+1})^{J+1},0^{N-J-1}\bigr)$ if $J\le N-2$, and

$$
\mathcal B(\Theta)=\Bigl\lbrace x:\ x_t=2\pi k_t-\frac\beta N,\ k_t\in\mathbb Z_{\ge1},\ \sum_tk_t=J+1\Bigr\rbrace\qquad\text{if }J\ge N-1 .
$$

Then

$$
\min_{\Sigma_N(\Theta)}F=\min\Bigl\lbrace N f\Bigl(\frac\alpha N\Bigr),\ n\thinspace f\Bigl(\frac\beta n\Bigr)\Bigr\rbrace . \tag{3}
$$

The first number is the cost of every point of $\mathcal F(\Theta)$, the second that of every point of $\mathcal B(\Theta)$. If $N=2$ and $\alpha=\pi$, every point of $\Sigma_2(\Theta)$ is a minimiser. In all other cases the set of minimisers is

| case | minimisers |
| --- | --- |
| $\alpha<\pi$ | $\mathcal F(\Theta)$ |
| $\alpha=\pi$, $J\le N-2$ | $\mathcal F(\Theta)$ |
| $\alpha=\pi$, $J\ge N-1$ | $\mathcal F(\Theta)\cup\mathcal B(\Theta)$ |
| $\alpha>\pi$, $J\ge N-1$ | $\mathcal B(\Theta)$ |
| $\alpha>\pi$, $J\le N-2$ | $\mathcal F(\Theta)$ for $\alpha<\alpha_{N,J}$, $\mathcal F(\Theta)\cup\mathcal B(\Theta)$ for $\alpha=\alpha_{N,J}$, $\mathcal B(\Theta)$ for $\alpha>\alpha_{N,J}$ |

For $N\ge3$ the number $\alpha_{N,J}$ decreases strictly in $J$.

In words: the total falls short of a multiple of $2\pi$ or exceeds it, and the steps share either the excess $\alpha$ or the shortfall $\beta$ equally. Sharing the shortfall needs steps of nearly a full turn, and with only $J$ full turns in the total there can be at most $J+1$ of them.

**Corollary 5 (equal steps, uncapped model).**

1. Let $N\ge3$. For $0\le\Theta<\Theta^U_N$ the equal split is the only minimiser. At $\Theta^U_N$ the minimisers are the equal split and the $N$ single jumps, that is, the orders of $(\Theta,0^{N-1})$. For $\Theta^U_N<\Theta<2\pi$ the minimisers are exactly the $N$ single jumps. For $N=2$ the same holds with $\Theta^U_2=\pi$, except that every split is a minimiser at $\Theta=\pi$.
2. The equal split is the only minimiser if and only if $\Theta\in[0,\Theta^U_N)\cup\bigl((2N-1)\pi,2N\pi\bigr)$.
3. The equal split is a minimiser if and only if $\Theta\le\Theta^U_N$ or $\lvert\Theta-2\pi Nm\rvert\le\pi$ for some integer $m\ge1$.

**Theorem 6 (size of the uncapped threshold).** $\Theta^U_N$ increases strictly in $N$ and tends to $2\pi$. For $N\ge3$

$$
\Bigl\lvert2\pi-\Theta^U_N-\frac{2\pi}{\sqrt N+1}\Bigr\rvert\le\frac{\pi^6}{24\thinspace N^{3/2}},\qquad
2\pi-\Theta^U_N=\frac{2\pi}{\sqrt N+1}+\frac{\pi^3}{3N^{3/2}}+O\Bigl(\frac1{N^2}\Bigr).
$$

**Values in degrees.**

| $N$ | 2 | 3 | 4 | 5 | 6 | 10 | 20 | 100 | 1000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\Theta_N$ | 180 | 218.25 | 261.20 | 305.71 | 350.92 | 534.34 | 997.07 | 4710.74 | 46503.34 |
| $\Theta_N/N$ | 90 | 72.75 | 65.30 | 61.14 | 58.49 | 53.43 | 49.85 | 47.11 | 46.50 |
| $\Theta^U_N$ | 180 | 205.59 | 222.34 | 234.39 | 243.61 | 266.45 | 291.01 | 326.86 | 348.95 |

| step size $c$ | $80^\circ$ | $70^\circ$ | $60^\circ$ | $50^\circ$ | $48^\circ$ | $47^\circ$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $N_0(c)$ | 3 | 4 | 6 | 20 | 44 | 119 |

**Example.** Take 20 steps of $0.9$ rad, that is $51.57^\circ$ each, so $\Theta=18$. Equal steps cost $20f(0.9)=7.56780\ldots$ One half-turn and 19 equal steps of $\frac{18-\pi}{19}$ rad cost $7.51968\ldots$ Every one of the 20 equal steps lies well inside the range where $f$ is convex, and still they are not the cheapest choice. By Theorem 1 the 20 orders of the second choice are the minimisers, since $\tau_1=17.40\ldots<18<\pi+\Theta_{19}=\tau_2$.

### 3.1 Why $46.44^\circ$ and not $90^\circ$

Draw the graph of $f$ on $[0,\pi]$ and its tangent at $c$. The graph bends upwards up to $\frac\pi2$ and downwards afterwards, and at $\pi$ it has reached the height 2. For small $c$ the tangent passes below the end point $(\pi,2)$. For $c=c^\ast$ it passes exactly through this point, because $f(c)+(\pi-c)\sin c=2$ is the equation $(\pi-c)\tan\frac c2=1$ in another form. For $c>c^\ast$ the end point lies below the tangent.

```text
 cost
   2 |                                                         ********  (pi, 2)
     |                                                    *****  ....
     |                                                ****    ...
     |                                             ***    ....
     |                                          ***    ...
     |                                       ***   ....
     |                                    ***   ...
     |                                  **  ....
   1 |                               *** ...
     |                             **....
     |                          ***..             *  the graph of 1 - cos x
     |                       ***..                .  its tangent at c*
     |                    ***.
     |                 ***.
     |             ****
     |        *****.
   0 |********..
     +----------------|--------------|-------------------------------|
     0             c* = 46.44        90                             180 degrees
```

If $c\le c^\ast$, the graph is nowhere below the tangent at $c$. Adding this inequality for $N$ steps with mean $c$ shows at once that equal steps are optimal, for every $N$. If $c>c^\ast$, a few steps $\pi$ together with steps a little smaller than $c$ are cheaper, once $N$ is so large that the mean can be kept at $c$ with small changes.

Convexity at the point $c$ decides something else. For $0<\Theta/N<\frac\pi2$ the equal split is a strict local minimum of $F$ on its total, because $f''>0$ near $\Theta/N$. For $\frac\pi2<\Theta/N<\pi$ it is a strict local maximum. So for $\Theta_N<\Theta<N\frac\pi2$ a small disturbance of the equal steps never pays, and a large one does.

### 3.2 What this means for the sections of the book

- *Sections 39.8.1.1 and 39.9.1.* The condition $\Theta<\pi$ can be replaced by $\Theta<\Theta_N$, and this is the exact range apart from the trivial total $N\pi$. For $N=2$ it is the old condition. For $N=3$ it is $\Theta<218.25^\circ$. The largest size below a half-turn for which equal steps are optimal for every $N$ is $c^\ast$, not $\frac\pi2$. The range $[0,\frac\pi2]$ does suffice if all competitors are also restricted to it, by strict convexity.
- *Section 37.2.2, item 3.* With steps of at most $\pi$, as in the definition of the step angle in Section 37.2.1, the exact range is again $\Theta<\Theta_N$. Now let the steps be arcs without a cap and $\Theta<2\pi$. Then equal steps are the only minimiser exactly for $\Theta<\Theta^U_N$. Between $\Theta^U_N$ and $2\pi$ the minimisers are the single jumps, that is, $N-1$ idle steps and one step $\Theta$, the pattern which the section compares with the uniform cadence. For four steps over $220^\circ$ equal steps cost $1.7057$ and the jump $1.7660$. Over $230^\circ$ equal steps cost $1.8508$ and the jump $1.6428$. The example of the page, four steps over $120^\circ$, lies inside the range of the law, with costs $0.5359$ and $1.5$.
- Section 37.2.2 also uses the cost $-\ln\cos^2\frac x2$. It is strictly convex on all of $[0,\pi)$ and infinite at $\pi$. So if steps are at most $\pi$, equal steps are the only minimiser for this cost at every total below $N\pi$, and there is no threshold.
- Without the cap there is no $c$ with $0<c<2\pi$ for which equal steps of size $c$ are optimal for every $N$. By Corollary 5.3 equal steps of size $c$ are a minimiser only if $Nc\le\Theta^U_N<2\pi$ or $\lvert c-2\pi m\rvert\le\frac\pi N$ for some integer $m\ge1$, and both fail for large $N$. Steps of a full turn, $c=2\pi$, cost nothing and are a minimiser for every $N$, but never the only one.

## 4. Two steps

**Lemma 1.** Let $x$ minimise $F$ on $X_N(\Theta)$ or on $\Sigma_N(\Theta)$. Then every pair $(x_i,x_j)$ with $i\ne j$ minimises $f(u)+f(v)$ among all pairs $(u,v)$ with the same sum that are allowed in the model. If $x_i,x_j$ are replaced by another cheapest pair with the same sum, the result is again a minimiser.

*Proof.* The replacement keeps the total and changes $F$ by the difference of the pair costs. $\square$

By the product formula for the sum of two cosines,

$$
f(u)+f(v)=2-2\cos\frac{u+v}2\cos\frac{u-v}2 . \tag{4}
$$

**Lemma 2 (pairs with cap).** Let $0\le s\le2\pi$. Among the pairs in $[0,\pi]^2$ with sum $s$ the cost is smallest

- exactly for $u=v$ if $s<\pi$,
- exactly for the pairs that contain $\pi$ if $s>\pi$,
- for all pairs if $s=\pi$, with the constant cost 2.

*Proof.* Let $d=u-v$. It ranges over $[-L,L]$ with $L=\min(s,2\pi-s)\le\pi$, and $\cos\frac d2$ decreases strictly in $\lvert d\rvert$ there. In (4) the factor $\cos\frac s2$ is positive for $s<\pi$, so the minimum is at $d=0$. It is negative for $s>\pi$, so the minimum is at $\lvert d\rvert=L=2\pi-s$, that is, at the pair $\pi,s-\pi$. It is zero for $s=\pi$. $\square$

**Lemma 3 (pairs without cap).** Let $s\ge0$. Among the pairs in $[0,\infty)^2$ with sum $s$:

1. For $s<\pi$ the cost is smallest exactly for $u=v$. For $\pi<s<2\pi$ it is smallest exactly for the pairs that contain $0$. For $s=\pi$ it is constant.
2. For $s\ge2\pi$ the smallest cost is $2-2\lvert\cos\frac s2\rvert$. If $\cos\frac s2\ne0$, it is attained exactly if $u-v=2\pi m$ with an integer $m$ that is even for $\cos\frac s2>0$ and odd for $\cos\frac s2<0$. If $\cos\frac s2=0$, that is $s\in\pi+2\pi\mathbb Z$, the cost is constant and equal to 2.

*Proof.* Part 1: $d=u-v$ ranges over $[-s,s]$ and $\lvert\frac d2\rvert<\pi$, so $\cos\frac d2$ decreases strictly in $\lvert d\rvert$. Argue as for Lemma 2. Now the end points are $\lvert d\rvert=s$, the pairs with a zero. Part 2: $\frac d2$ ranges over $[-\frac s2,\frac s2]\supseteq[-\pi,\pi]$, so $\cos\frac d2$ takes all values in $[-1,1]$. By (4) the minimum is attained exactly if $\cos\frac d2$ is the sign of $\cos\frac s2$. $\square$

The parity in part 2 matters. For $s=2\pi$ the pair $(\pi,\pi)$ has difference 0 and cost 4, while $(2\pi,0)$ costs 0.

## 5. The thresholds and the tangent line

**Lemma 4.** Let $n\ge2$. Then $D_n(n\pi)=0$.

- For $n=2$ we have $D_2(\pi)=0$ and $D_2<0$ on $(\pi,2\pi)$.
- For $n\ge3$ there is exactly one $\Theta_n\in(\pi,n\pi)$ with $D_n(\Theta_n)=0$. Here $\Theta_n<n\frac\pi2$, $D_n>0$ on $[\pi,\Theta_n)$ and $D_n<0$ on $(\Theta_n,n\pi)$.

*Proof.* $D_n(n\pi)=2+2(n-1)-2n=0$. Let $u=\frac{s-\pi}{n-1}$ and $v=\frac sn$. Then

$$
D_n'(s)=\sin u-\sin v=2\cos\frac{u+v}2\sin\frac{u-v}2,\qquad u-v=\frac{s-n\pi}{n(n-1)}\in\Bigl[-\frac\pi n,0\Bigr].
$$

So $\sin\frac{u-v}2<0$ for $s<n\pi$. The sum $u+v$ increases strictly from $\frac\pi n$ at $s=\pi$ to $2\pi$ at $s=n\pi$. Let $s_0$ be the point with $u+v=\pi$. Then $D_n$ decreases strictly on $[\pi,s_0]$ and increases strictly on $[s_0,n\pi]$. Since $D_n(n\pi)=0$, it is negative on $[s_0,n\pi)$.

For $n=2$, $D_2(\pi)=2-2f(\frac\pi2)=0$, and the claim follows. For $n\ge3$, $\sin x<x$ gives

$$
D_n(\pi)=2-2n\sin^2\frac\pi{2n}>2-\frac{\pi^2}{2n}\ge2-\frac{\pi^2}6>0 .
$$

So $D_n$ has exactly one zero in $(\pi,n\pi)$, it lies in $(\pi,s_0)$, and the signs are as stated. At $s=n\frac\pi2$ we have $v=\frac\pi2$ and $u<v$, so $n\frac\pi2<s_0$. Also $u=\frac\pi2-\frac\pi{2(n-1)}$, so

$$
D_n\Bigl(\frac{n\pi}2\Bigr)=2+(n-1)\Bigl(1-\sin\frac\pi{2(n-1)}\Bigr)-n=1-(n-1)\sin\frac\pi{2(n-1)}<0
$$

by Jordan's inequality $\sin x>\frac{2x}\pi$ for $0<x<\frac\pi2$. Hence $\Theta_n<n\frac\pi2$. $\square$

**Lemma 5 (the tangent line).** For $0<c<\frac\pi2$ let $\ell_c(x)=f(c)+(x-c)\sin c$ be the tangent of $f$ at $c$. For $0\le c\le\pi$ let

$$
G(c)=1+\cos c-(\pi-c)\sin c .
$$

1. $G$ has exactly one zero in $(0,\pi)$. This zero is $c^\ast=\pi-2w^\ast$, and $c^\ast<\frac\pi3$. $G>0$ on $(0,c^\ast)$ and $G<0$ on $(c^\ast,\pi)$. Moreover $(\pi-c^\ast)\tan\frac{c^\ast}2=1$ and $w^\ast>\frac\pi3$, and $\tan u<2u$ for $0<u<w^\ast$.
2. For $0<c\le c^\ast$ we have $f\ge\ell_c$ on $[0,\pi]$. Equality holds only at $x=c$, and for $c=c^\ast$ also at $x=\pi$.

*Proof.* (1) $G'(c)=-(\pi-c)\cos c$. So $G$ decreases strictly on $[0,\frac\pi2]$ from $2$ to $1-\frac\pi2<0$ and increases strictly on $[\frac\pi2,\pi]$ to $G(\pi)=0$. This gives the one zero and the signs. For $c=\pi-2u$ with $0<u<\frac\pi2$ we have $1+\cos c=2\sin^2u$ and $\sin c=2\sin u\cos u$, so

$$
G(\pi-2u)=2\sin u\cos u\thinspace(\tan u-2u).
$$

So the zero of $G$ corresponds to the zero of $\tan u-2u$ in $(0,\frac\pi2)$, which is therefore unique, and $\tan u<2u$ exactly for $\pi-2u>c^\ast$, that is $u<w^\ast$. With $c^\ast=\pi-2w^\ast$ we get $(\pi-c^\ast)\tan\frac{c^\ast}2=2w^\ast\cot w^\ast=1$. Finally $G(\frac\pi3)=\frac32-\frac\pi{\sqrt3}<0$, so $c^\ast<\frac\pi3$ and $w^\ast>\frac\pi3$.

(2) The derivative of $f-\ell_c$ is $\sin x-\sin c$. It is negative on $[0,c)$, positive on $(c,\pi-c)$ and negative on $(\pi-c,\pi]$. So the minimum of $f-\ell_c$ on $[0,\pi]$ is attained at $c$, where the value is $0$, or at $\pi$, where the value is $2-f(c)-(\pi-c)\sin c=G(c)$, and nowhere else. $\square$

**Lemma 6.** $c^\ast n<\Theta_n<c^\ast n+2w^\ast$ for all $n\ge2$.

*Proof.* Write $\ell$ for the tangent at $c^\ast$. It is an affine function with $\ell(\pi)=2$. If numbers $z_1,\dots,z_n$ have mean $z$, then $\sum_i\ell(z_i)=n\ell(z)$.

*Lower bound.* For $n=2$ it says $2c^\ast<\pi$, which holds. Let $n\ge3$. If $nc^\ast\le\pi$, use $\Theta_n>\pi$. Otherwise put $u=\frac{nc^\ast-\pi}{n-1}$. The numbers $\pi,u,\dots,u$ have mean $c^\ast$, and $0<u<c^\ast$, so $f(u)>\ell(u)$. Hence $D_n(nc^\ast)=2+(n-1)f(u)-nf(c^\ast)>\ell(\pi)+(n-1)\ell(u)-n\ell(c^\ast)=0$. By Lemma 4, $nc^\ast<\Theta_n$.

*Upper bound.* Let $s=nc^\ast+2w^\ast=(n-1)c^\ast+\pi$ and $v=\frac sn$. Then $\frac{s-\pi}{n-1}=c^\ast$ and $c^\ast<v<\pi$, so $f(v)>\ell(v)$ and $D_n(s)=\ell(\pi)+(n-1)\ell(c^\ast)-nf(v)=n\ell(v)-nf(v)<0$. By Lemma 4, $s>\Theta_n$. $\square$

## 6. Proof of Theorem 1

**The order of the $\tau_k$.** $\tau_1=\Theta_N\ge\pi$ and $\tau_{N-1}=(N-2)\pi+\Theta_2=(N-1)\pi$. For $1\le k\le N-2$ let $n=N-k+1\ge3$. By Lemma 6

$$
\Theta_n-\Theta_{n-1}<c^\ast n+2w^\ast-c^\ast(n-1)=c^\ast+2w^\ast=\pi, \tag{5}
$$

so $\tau_{k+1}-\tau_k=\pi-(\Theta_n-\Theta_{n-1})>0$. Since $\Theta_n\ge\pi$, also $\tau_k\ge k\pi$.

**Lemma 7 (structure).** Let $\Theta<N\pi$, let $x$ be a minimiser of the capped model, and let $k$ be the number of its half-turns. Then either $x$ is an order of $c_k(\Theta)$, or $\Theta=(N-1)\pi$, $k=N-2$ and the two other coordinates are $a$ and $\pi-a$ with $0<a<\frac\pi2$.

*Proof.* Let $R$ be the set of indices with $x_t<\pi$. It is not empty. By Lemmas 1 and 2, two coordinates with indices in $R$ have sum at most $\pi$, since a larger sum forces a coordinate $\pi$. If their sum is less than $\pi$, they are equal.

If all coordinates in $R$ are equal, $x$ is an order of $c_k(\Theta)$. Otherwise some $x_i\ne x_j$ with $i,j\in R$, and so $x_i+x_j=\pi$. Say $x_i=a<\frac\pi2<x_j=\pi-a$. Here $a>0$ because $x_j<\pi$. Suppose there is a third index $m\in R$. From $x_m+x_j\le\pi$ we get $x_m\le a$. The coordinates $x_m$ and $x_i$ are equal or have sum $\pi$, and in the second case $x_m=\pi-a>a$. So $x_m=a$. Replace $(x_i,x_j)$ by $(0,\pi)$. By Lemma 2 the cost of the pair is 2 in both cases, so the new point is a minimiser. But its coordinates $0$ and $a$ at $i$ and $m$ are unequal with sum less than $\pi$. This is a contradiction. So $R=\lbrace i,j\rbrace$, $k=N-2$ and $\Theta=(N-2)\pi+\pi$. $\square$

**Lemma 8.** Let $h_k(\Theta)=2k+(N-k)f\bigl(\frac{\Theta-k\pi}{N-k}\bigr)$ be the cost of $c_k(\Theta)$. For $1\le k\le N-1$ and $k\pi\le\Theta\le N\pi$

$$
h_k(\Theta)-h_{k-1}(\Theta)=D_{N-k+1}\bigl(\Theta-(k-1)\pi\bigr).
$$

*Proof.* Put $n=N-k+1$ and $s=\Theta-(k-1)\pi$. Then $h_k=2(k-1)+2+(n-1)f\bigl(\frac{s-\pi}{n-1}\bigr)$ and $h_{k-1}=2(k-1)+nf\bigl(\frac sn\bigr)$. $\square$

**The minimisers.** Let $0\le\Theta<N\pi$. The points $c_k(\Theta)$ exist for the *admissible* indices $k\le N-1$ with $k\pi\le\Theta$. By Lemma 7 every minimiser is an order of one of them, or $\Theta=(N-1)\pi$ and it is an order of $(\pi^{N-2},a,\pi-a)$. In the second case its cost is $2(N-2)+2=2(N-1)=h_{N-1}(\Theta)$. So the minimum of $F$ is the least $h_k(\Theta)$ over the admissible $k$.

Let $k\ge1$ be admissible, $n=N-k+1$ and $s=\Theta-(k-1)\pi$. Then $\pi\le s<n\pi$, and by Lemmas 4 and 8 the difference $h_k-h_{k-1}$ is positive, zero or negative according as $s<\Theta_n$, $s=\Theta_n$ or $s>\Theta_n$. This is the same as $\Theta<\tau_k$, $\Theta=\tau_k$ or $\Theta>\tau_k$. Let $j$ be the number of $k\le N-1$ with $\tau_k<\Theta$. These are the indices $1,\dots,j$, and they are admissible because $k\pi\le\tau_k<\Theta$.

- If $\Theta$ is none of the $\tau_k$, then $h_0>h_1>\dots>h_j$, and after $j$ the admissible $h_k$ increase strictly. Only $k=j$ gives the minimum. This proves parts 1 and 2, where $\binom Nj$ is the number of orders because $y<\pi$.
- If $\Theta=\tau_{j+1}$, then $h_j=h_{j+1}$, and the minimum is attained exactly for $k=j$ and $k=j+1$. For $j+1\le N-2$ this is part 3.
- If $\Theta=\tau_{N-1}=(N-1)\pi$, the minimum is $h_{N-1}=2(N-1)$. It is attained by the orders of $c_{N-1}=(\pi^{N-1},0)$, of $c_{N-2}=(\pi^{N-2},\frac\pi2,\frac\pi2)$ and of all $(\pi^{N-2},a,\pi-a)$. The last family contains the first two. This is part 4. $\square$

## 7. Proofs of Corollary 2 and Theorem 3

**Corollary 2, part 1.** For $\Theta<\Theta_N$ use Theorem 1. At $\Theta=\Theta_N$ the equal split is a minimiser, and $c_1(\Theta_N)$ is another one, for $N=2$ by part 4 of Theorem 1. Let $\Theta_N<\Theta<N\pi$. By Theorem 1 every minimiser is an order of $c_j(\Theta)$ with $1\le j\le N-1$, which contains both $\pi$ and a smaller coordinate, or $\Theta=(N-1)\pi$ and it is an order of $(\pi^{N-2},a,\pi-a)$. In the second case $N\ge3$, because $\Theta_2=\pi$, so the point contains $\pi$, and it is not the equal split because its last two coordinates have sum $\pi$. At $\Theta=N\pi$ the only point is the equal split.

**Part 2.** The first sentence is part 1 for $\Theta=Nc<N\pi$. The four cases follow from Theorem 3.2, from $\Theta_2/2=\frac\pi2$ and from $\Theta_N/N>c^\ast$. $\square$

**Theorem 3, part 1** is Lemma 6 and Lemma 4.

**Part 2.** The limit follows from part 1. For the strict decrease let $N\ge2$ and $c=\frac{\Theta_{N+1}}{N+1}$. By Lemma 4 applied to $N+1\ge3$ we have $c<\frac\pi2$. Equal steps of size $c$ are a minimiser for $N+1$ steps. Let $x\in X_N(Nc)$. Appending the step $c$ gives a point of $X_{N+1}((N+1)c)$, so $F(x)+f(c)\ge(N+1)f(c)$ and $F(x)\ge Nf(c)$. So equal steps of size $c$ are also a minimiser for $N$ steps, and $c\le\Theta_N/N$ by Corollary 2.1. Suppose $c=\Theta_N/N$. For $N=2$ this contradicts $c<\frac\pi2$. For $N\ge3$ the point $(\pi,y^{N-1})$ with $y=\frac{Nc-\pi}{N-1}<c$ is another minimiser for $N$ steps. Appending $c$ gives a minimiser for $N+1$ steps at the total $\Theta_{N+1}$ with the unequal coordinates $y$ and $c$ below $\pi$. This contradicts Theorem 1.3, since both $c_0$ and $c_1$ have only one value below $\pi$. So $c<\Theta_N/N$.

For the gaps let $n\ge3$. The strict decrease gives $\Theta_n-\Theta_{n-1}<\frac{\Theta_{n-1}}{n-1}\le\frac\pi2$, so $\tau_{k+1}-\tau_k=\pi-(\Theta_n-\Theta_{n-1})>\frac\pi2$ for $k\le N-2$. The last gap is $\pi$.

**Part 3.** Write $w=w^\ast$. For $n\ge2$, $\frac\pi n\le c<\pi$ and $t=\frac1{n-1}$ we have $\frac{nc-\pi}{n-1}=c-(\pi-c)t$, and (1) becomes

$$
D_n(nc)=1+\cos c+\frac{\cos c-\cos\bigl(c-(\pi-c)t\bigr)}t=\Psi(c,t),\qquad
\Psi(c,t)=1+\cos c-(\pi-c)\int_0^1\sin\bigl(c-(\pi-c)tr\bigr)\thinspace dr . \tag{6}
$$

The function $\Psi$ is real-analytic on $\mathbb R^2$, and $\Psi(c,0)=G(c)$. We have $\Psi(c^\ast,0)=0$ and $\partial_c\Psi(c^\ast,0)=G'(c^\ast)=-2w\cos c^\ast\ne0$. By the implicit function theorem all zeros of $\Psi$ near $(c^\ast,0)$ lie on the graph of an analytic function $c(t)$ with $c(0)=c^\ast$. By part 1, $\Theta_n/n\to c^\ast$, so $\Theta_n/n=c\bigl(\frac1{n-1}\bigr)$ for large $n$.

Expanding the numerator in (6) gives

$$
\Psi(c,t)=G(c)+\frac t2(\pi-c)^2\cos c+\frac{t^2}6(\pi-c)^3\sin c+O(t^3).
$$

Put $c(t)=c^\ast+pt+kt^2+O(t^3)$, $C=\cos c^\ast$ and $S=\sin c^\ast$, and use $\pi-c^\ast=2w$, $G'(c^\ast)=-2wC$ and $G''(c^\ast)=C+2wS$. The coefficient of $t$ is $-2wCp+2w^2C=0$, so $p=w$. The coefficient of $t^2$ is

$$
-2wCk+\frac{w^2}2(C+2wS)+\frac w2\bigl(-4wC-4w^2S\bigr)+\frac{4w^3}3S=0,
$$

so $k=-\frac{3w}4+\frac{w^2}6\tan c^\ast$. From $\tan w=2w$ we get $\tan c^\ast=-\tan2w=\frac{4w}{4w^2-1}$. With $n=1+\frac1t$,

$$
\Theta_n=n\thinspace c(t)=c^\ast n+w+(w+k)t+O(t^2)=c^\ast n+w+\frac{w+k}n+O\Bigl(\frac1{n^2}\Bigr),
$$

and $w+k=\frac w4+\frac{2w^3}{3(4w^2-1)}=\kappa$. The same argument gives further terms.

**Part 4.** Note $\pi-c^\ast=2w^\ast$. For $\Theta=N\pi$ we have $q=N$, and there are $N$ half-turns. Let $\Theta<N\pi$ and let $x$ be a minimiser with $j$ half-turns.

Suppose first that $x$ is an order of $c_j(\Theta)$. If $j\ge1$, then $\Theta\ge\tau_j$ by Theorem 1, and Lemma 6 gives $\Theta>(j-1)\pi+c^\ast(N-j+1)$, that is $q>j-1$. For $j=0$ this holds because $q\ge0$. If $j\le N-2$, then $\Theta\le\tau_{j+1}=j\pi+\Theta_{N-j}<j\pi+c^\ast(N-j)+2w^\ast$, that is $q<j+1$. For $j=N-1$ this holds because $q<N$.

If $x$ is not of this form, then $\Theta=(N-1)\pi$ and $j=N-2$. Here $q>N-2$ and $q<N-1$, because $q=N-2+\frac{\pi-2c^\ast}{\pi-c^\ast}$.

If $q$ is an integer, then $j=q$. The total $(N-1)\pi$ is excluded by the last sentence, so $x$ is an order of $c_q(\Theta)$, whose remaining steps are $\frac{\Theta-q\pi}{N-q}=c^\ast$ for $q<N$. $\square$

## 8. Two comparisons

**Lemma 9.** Let $\theta>0$.

1. The function $r\mapsto rf(\theta/r)$ increases strictly for real $r\in[\frac\theta{2\pi},\frac\theta\pi]$.
2. The numbers $nf(\theta/n)$ decrease strictly for all integers $n\ge2$ if $\theta\le\pi$, and for all integers $n\ge3$ if $\theta<2\pi$.
3. $f(\theta)\ge2f(\frac\theta2)$ for $0<\theta\le\pi$, with equality only for $\theta=\pi$. So the numbers $P(n)=nf(\frac\pi n)$ satisfy $P(1)=P(2)=2>P(3)>P(4)>\cdots$

*Proof.* With $u=\frac\theta{2r}$ we have $rf(\theta/r)=\theta\frac{\sin^2u}u$, and

$$
\frac d{du}\frac{\sin^2u}u=\frac{\sin u\thinspace(2u\cos u-\sin u)}{u^2}.
$$

In part 1 $u$ runs over $[\frac\pi2,\pi]$, and the derivative is negative inside. Larger $r$ means smaller $u$. In part 2 we have $u\le\frac\pi4$ or $u<\frac\pi3$, so $u<w^\ast$ and $\tan u<2u$ by Lemma 5. The derivative is positive, and larger $n$ means smaller $u$. For part 3, $f(\theta)-2f(\frac\theta2)=2\cos\frac\theta2\bigl(1-\cos\frac\theta2\bigr)$. $\square$

## 9. Proof of Theorem 4

**The thresholds $\alpha_{N,J}$.** Let $N\ge3$ and $0\le J\le N-2$. On $[\pi,2\pi]$ let $g_J(\alpha)=Nf\bigl(\frac\alpha N\bigr)-(J+1)f\bigl(\frac{2\pi-\alpha}{J+1}\bigr)$. Its derivative $\sin\frac\alpha N+\sin\frac{2\pi-\alpha}{J+1}$ is positive on $(\pi,2\pi)$. By Lemma 9.3, $g_J(\pi)=P(N)-P(J+1)<0$, because $J+1\le N-1$ and $N-1\ge2$. Also $g_J(2\pi)=Nf(\frac{2\pi}N)>0$. So (2) has exactly one solution in $(\pi,2\pi)$, and $g_J$ is negative before and positive after it. For $0<\beta<\pi$ the numbers $(J+1)f(\frac\beta{J+1})$ decrease strictly in $J\ge0$ by Lemma 9, so $g_{J+1}>g_J$ on $(\pi,2\pi)$ and $\alpha_{N,J+1}<\alpha_{N,J}$.

**Residues.** For $x\in\Sigma_N(\Theta)$ let $r_t\in[0,2\pi)$ be the residue of $x_t$ modulo $2\pi$ and $K(x)=\sum_t\lfloor\frac{x_t}{2\pi}\rfloor$ the number of *free turns*. Then $\sum_tr_t=\Theta-2\pi K(x)$ and $F(x)=\sum_tf(r_t)$. If $x_i\ge2\pi$, we may *move a free turn* from $i$ to $j$, that is, replace $x_i,x_j$ by $x_i-2\pi,x_j+2\pi$. This changes neither the residues nor $F$.

**Lemma 10 (bound modulo $2\pi$).** Let $y\in\mathbb R^N$ with $\sum_ty_t\in\Theta+2\pi\mathbb Z$, and let $\varphi\in[0,\pi]$ be the distance from $\Theta$ to $2\pi\mathbb Z$. Then $F(y)\ge Nf(\frac\varphi N)$. Equality holds if and only if

- there is a sign $\sigma=\pm1$ with $\sigma\varphi\in\Theta+2\pi\mathbb Z$ and $y_t\in\frac{\sigma\varphi}N+2\pi\mathbb Z$ for all $t$, or
- $N=2$ and $\varphi=\pi$.

*Proof.* Let $H(A)$ be the minimum of the capped model at the total $A\in[0,N\pi]$. It increases strictly in $A$. Indeed, for $A<A'$ take a minimiser at $A'$ and decrease some of its coordinates until the total is $A$. As $f$ increases strictly on $[0,\pi]$, this lowers $F$.

Let $z_t\in(-\pi,\pi]$ with $z_t\in y_t+2\pi\mathbb Z$, $A=\sum_t\lvert z_t\rvert$ and $S=\sum_tz_t$. Then $S\in\Theta+2\pi\mathbb Z$, so $\varphi\le\lvert S\rvert\le A$. Hence

$$
F(y)=\sum_tf(\lvert z_t\rvert)\ge H(A)\ge H(\varphi)=Nf\Bigl(\frac\varphi N\Bigr).
$$

The last step is Theorem 1, since $\varphi\le\pi\le\tau_1$. If equality holds, then $A=\varphi=\lvert S\rvert$. So all nonzero $z_t$ have the same sign $\sigma$, and $S=\sigma\varphi$. Moreover $(\lvert z_t\rvert)$ is a minimiser of the capped model at the total $\varphi$. By Theorem 1 all $\lvert z_t\rvert=\frac\varphi N$, unless $N=2$ and $\varphi=\pi$. Conversely, the points of the first kind give equality, and for $N=2$, $\varphi=\pi$ formula (4) gives $F(y)=2=2f(\frac\pi2)$ for every $y$. $\square$

**Lemma 11 (a free turn makes all residues equal).** Let $N\ge3$ and $\Theta\notin\pi\mathbb Z$. If $x$ is a minimiser of the uncapped model with $K(x)\ge1$, then all residues of $x$ are equal.

*Proof.* *Step 1. For all $i\ne j$ we have $r_i=r_j$ or $r_i+r_j\in\pi+2\pi\mathbb Z$.* Move a free turn to $i$ if neither $x_i$ nor $x_j$ is at least $2\pi$. This gives a minimiser $x'$ with the same residues and $x_i'+x_j'\ge2\pi$. Now Lemmas 1 and 3.2 give the claim.

*Step 2.* Suppose $r_i\ne r_j$. With $x'$ as in step 1, $s=x'_i+x'_j$ lies in $\pi+2\pi\mathbb Z$ and $s\ge2\pi$, so $s\ge3\pi$. The pair $(0,s)$ has the same cost 2 by Lemma 3.2. Replacing $(x'_i,x'_j)$ by it gives a minimiser $x''$ with $K(x'')\ge1$ and residues $r_i''=0$ and $r_j''=\pi$. For every other index $m$, step 1 for $x''$ and the pair $i,m$ gives $r_m''\in\lbrace0,\pi\rbrace$. Then $\Theta\in\pi\mathbb Z$, a contradiction. $\square$

**Lemma 12 (no free turn).** Let $N\ge3$ and $\pi<\alpha<2\pi$. If $x$ is a minimiser of the uncapped model with all $x_t<2\pi$, then $x$ is the equal split and $\frac\Theta N\le\frac\pi2$, or $x$ is an order of $B_q=\bigl((\frac\Theta q)^q,0^{N-q}\bigr)$ for an integer $q\le N$ with $\frac\Theta{2\pi}<q<\frac\Theta\pi$.

*Proof.* Call a coordinate *low* if it is at most $\pi$ and *high* if it lies in $(\pi,2\pi)$. By Lemmas 1 and 3:

(a) *If there is a high coordinate $h$, every low coordinate $a$ is $0$.* The sum $s=a+h$ lies in $(\pi,3\pi)$. If $s\ge2\pi$, then $s\notin\pi+2\pi\mathbb Z$, so $h-a\in2\pi\mathbb Z$, which contradicts $0<h-a<2\pi$. So $\pi<s<2\pi$, and one of the two is $0$.

(b) *Two high coordinates are equal or have sum $3\pi$.* Their sum lies in $(2\pi,4\pi)$ and their difference in $(-\pi,\pi)$.

(c) *Two low coordinates are equal if their sum is less than $\pi$, and their sum is not in $(\pi,2\pi)$.* In the second case one of them would be $0$ and the other larger than $\pi$.

*There is a high coordinate.* By (a) all low ones are $0$. Suppose two high ones are unequal. By (b) they have sum $3\pi$, and by Lemma 3.2 they can be replaced by $(\pi,2\pi)$ at the same cost. The new minimiser has a free turn and the residues $0$ and $\pi$, against Lemma 11. So all $q$ high coordinates are equal to $\frac\Theta q\in(\pi,2\pi)$.

*There is no high coordinate.* If some $x_t=\pi$, then by (c) every other coordinate is $0$ or $\pi$, against $\Theta\notin\pi\mathbb Z$. So all $x_t<\pi$, and by (c) any two are equal or have sum exactly $\pi$. Suppose they are not all equal. Then some pair is $a,\pi-a$ with $0<a<\frac\pi2$. As in Lemma 7 a third coordinate equals $a$, and replacing the pair by $(0,\pi)$ gives a minimiser with all coordinates below $2\pi$ that contains $\pi$ and $a$. Their sum lies in $(\pi,2\pi)$, against (c). So $x$ is the equal split, and $\frac{2\Theta}N\le\pi$. $\square$

**Proof of Theorem 4.** The points of $\mathcal F(\Theta)$ and $\mathcal B(\Theta)$ lie in $\Sigma_N(\Theta)$. Their costs are the two numbers in (3), because $f$ is even and has period $2\pi$. For $J\le N-2$ note $\frac\Theta{J+1}=2\pi-\frac\beta{J+1}$.

*Case $\alpha<\pi$.* Lemma 10 applies with $\varphi=\alpha$. For $\alpha>0$ only $\sigma=1$ is possible, for $\alpha=0$ the sign does not matter. So the minimisers are the $x$ with $x_t\ge0$, $x_t\in\frac\alpha N+2\pi\mathbb Z$ and total $\Theta$. This is $\mathcal F(\Theta)$, and (3) holds.

*Case $\alpha=\pi$.* For $N=2$ every point is a minimiser. Let $N\ge3$. By Lemma 10 the minimisers are the points of $\mathcal F(\Theta)$ and the $x$ with $x_t=2\pi k_t-\frac\pi N\ge0$, that is $k_t\ge1$, and $\sum_tk_t=J+1$. The latter exist exactly for $J\ge N-1$, and then they form $\mathcal B(\Theta)$. For $J\le N-2$ the second number in (3) is $P(J+1)>P(N)$, so (3) holds too.

*Case $\alpha>\pi$, $J\ge N-1$.* Lemma 10 applies with $\varphi=\beta\in(0,\pi)$, and only $\sigma=-1$ is possible. The minimisers are the $x$ with $x_t=2\pi k_t-\frac\beta N$, $k_t\ge1$ and $\sum_tk_t=J+1$, that is $\mathcal B(\Theta)$.

*Case $\alpha>\pi$, $J\le N-2$, $N=2$.* Then $J=0$ and $\pi<\Theta<2\pi$. By Lemma 3.1 the minimisers are $(\Theta,0)$ and $(0,\Theta)$. This is $\mathcal B(\Theta)$, as claimed with $\alpha_{2,0}=\pi$.

*Case $\alpha>\pi$, $J\le N-2$, $N\ge3$.* We show that every minimiser $x$ lies in $\mathcal F(\Theta)\cup\mathcal B(\Theta)$. All points of one set have the same cost, so the claim then follows from the sign of $g_J$.

- Let $K(x)\ge1$. By Lemma 11 all residues equal some $\rho$, and $N\rho=\Theta-2\pi K(x)=\alpha+2\pi i$ with $i=J-K(x)\le J-1$. As $\rho\ge0$ and $\alpha<2\pi$, $i\ge0$. Suppose $i\ge1$. If $\rho\le\pi$, the points of $\mathcal F(\Theta)$ are cheaper, because $0<\frac\alpha N<\rho\le\pi$. If $\rho>\pi$, let $\rho'=\rho+\frac{2\pi}N=\frac{\alpha+2\pi(i+1)}N$. Since $i+1\le J\le N-2$, we have $\rho'<2\pi$. A point with all residues $\rho'$ and $J-i-1=K(x)-1\ge0$ free turns has total $\Theta$, and it is cheaper, because $f$ decreases strictly on $[\pi,2\pi]$. Both contradict the choice of $x$. So $i=0$ and $x\in\mathcal F(\Theta)$.
- Let $K(x)=0$. Then Lemma 12 applies. If $x$ is the equal split and $J=0$, then $x\in\mathcal F(\Theta)$. If $x$ is the equal split and $J\ge1$, then $\frac\alpha N<\frac\Theta N\le\frac\pi2$, and the points of $\mathcal F(\Theta)$ are cheaper, a contradiction. If $x$ is an order of $B_q$, then $q>\frac\Theta{2\pi}\ge J$, so $q\ge J+1$. Here $\pi<\frac\Theta{J+1}<2\pi$, because $\Theta=2\pi J+\alpha>\pi(J+1)$. By Lemma 9.1, $B_{J+1}$ is cheaper than $B_q$ for $q>J+1$. So $q=J+1$ and $x\in\mathcal B(\Theta)$. $\square$

## 10. Proofs of Corollary 5 and Theorem 6

**Corollary 5, part 1** is Theorem 4 for $J=0$, where $\mathcal F(\Theta)$ consists of the equal split and $\mathcal B(\Theta)$ of the orders of $(\Theta,0^{N-1})$.

**Part 2.** For $\Theta<2\pi$ use part 1. Let $J\ge1$. If $\mathcal F(\Theta)$ consists of minimisers, there are $\binom{J+N-1}{N-1}\ge2$ of them. So the equal split can be the only minimiser only if exactly the points of $\mathcal B(\Theta)$ are minimisers. For $J\le N-2$ they contain the coordinate $0$. For $J\ge N-1$ the set $\mathcal B(\Theta)$ has one element exactly for $J+1=N$, and this is the equal split $x_t=2\pi-\frac\beta N$. So the condition is $J=N-1$ and $\alpha>\pi$. For $N=2$, $\alpha=\pi$ all points are minimisers.

**Part 3.** For $J=0$ use part 1. Let $J\ge1$. The equal split lies in $\mathcal F(\Theta)$ exactly if all $k_t$ can be equal, that is if $J=mN$ with $m\ge1$. Then $J\ge N-1$, and $\mathcal F(\Theta)$ consists of minimisers exactly for $\alpha\le\pi$, that is for $2\pi Nm\le\Theta\le2\pi Nm+\pi$. The equal split lies in $\mathcal B(\Theta)$ exactly if $J\ge N-1$ and $J+1=mN$ with $m\ge1$, and $\mathcal B(\Theta)$ consists of minimisers exactly for $\alpha\ge\pi$, that is for $2\pi Nm-\pi\le\Theta<2\pi Nm$. In the case $N=2$, $\alpha=\pi$ and $J\ge1$, $\Theta=(2J+1)\pi$ is $4\pi m+\pi$ for $J=2m$ and $4\pi m-\pi$ for $J=2m-1$, with $m\ge1$. So it satisfies the condition as well. $\square$

**Theorem 6, monotonicity.** $\Theta^U_2=\pi<\Theta^U_3$. Let $N\ge3$ and $g(\Theta)=Nf(\frac\Theta N)-f(\Theta)$, which is $g_0$ of Section 9. By Lemma 9.2 the function $(N+1)f(\frac\Theta{N+1})-f(\Theta)$ is smaller than $g$ on $(\pi,2\pi)$. So it is negative at $\Theta^U_N$, and $\Theta^U_{N+1}>\Theta^U_N$.

**Size.** Let $\varepsilon=\pi-\frac12\Theta^U_N\in(0,\frac\pi2)$. The equation $Nf(\frac\Theta N)=f(\Theta)$ becomes

$$
\sin\varepsilon=\sqrt N\sin\frac{\pi-\varepsilon}N .
$$

The right side is at most $\frac\pi{\sqrt N}$. By Jordan's inequality $\varepsilon\le\frac\pi2\sin\varepsilon\le\frac{\pi^2}{2\sqrt N}$. From $x-\frac{x^3}6\le\sin x\le x$ for $x\ge0$ we get

$$
\varepsilon-\frac{\varepsilon^3}6\le\frac{\pi-\varepsilon}{\sqrt N},\qquad
\varepsilon\ge\frac{\pi-\varepsilon}{\sqrt N}-\frac{\pi^3}{6N^{5/2}} .
$$

Hence $\varepsilon\bigl(1+\frac1{\sqrt N}\bigr)$ differs from $\frac\pi{\sqrt N}$ by at most the larger of $\frac{\varepsilon^3}6\le\frac{\pi^6}{48N^{3/2}}$ and $\frac{\pi^3}{6N^{5/2}}$, which is the first. Divide by $1+\frac1{\sqrt N}>1$ and multiply by 2. This is the first claim, since $2\varepsilon=2\pi-\Theta^U_N$. It also gives $\Theta^U_N\to2\pi$.

**Next term.** Now $\varepsilon=\frac\pi{\sqrt N}+O(\frac1N)$, so $\varepsilon^3=\pi^3N^{-3/2}+O(N^{-2})$. Expanding both sines,

$$
\varepsilon\Bigl(1+\frac1{\sqrt N}\Bigr)=\frac\pi{\sqrt N}+\frac{\varepsilon^3}6+O\bigl(N^{-5/2}\bigr)=\frac\pi{\sqrt N}+\frac{\pi^3}{6N^{3/2}}+O\bigl(N^{-2}\bigr).
$$

Divide by $1+\frac1{\sqrt N}$ and multiply by 2. $\square$

## 11. What is not covered

- The cap is $\pi$ or absent. Other caps $b>\frac\pi2$ are not treated. For $b\le\frac\pi2$ equal steps are the only minimiser for every total up to $Nb$, by strict convexity.
- All steps go along one great circle in one direction. If backward steps are allowed, only the total modulo $2\pi$ matters, and Lemma 10 gives the minimum and all minimisers.
- The remainders in Theorem 3.3 and in the second formula of Theorem 6 have no explicit constants.
- The theorems concern the sum of cosines. They say nothing about whether that sum is the right cost for a physical motion or for a chain of reasoning. In the book this reading is marked as a model.

## 12. Literature and what is new

**The case $\Theta\le\pi$.** For nonnegative steps with total at most $\pi$ the bound and its cases of equality are checked by the Lean kernel, [`sum_one_sub_cos_least_action`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Quantum/Algebra/Comparison/DiscreteLeastAction.lean#L173). The inequality of Lemma 10, without the cases of equality, is the lower end point of the interval in [`phase_chain_image`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Quantum/Foundation/PhaseRigidity/PhaseChainObservable.lean#L390), also checked by the Lean kernel, and is stated in [Chapter 1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch01-measurement.md) of the book. So the minimum value in Theorem 4 was known for $\alpha\le\pi$ and for $\alpha>\pi$, $J\ge N-1$. For $N=3$ and $\Theta=\pi$ the bound is the classical inequality $\cos A+\cos B+\cos C\le\frac32$ for the angles of a triangle.

**Sums of functions that are convex and then concave.** The step from pairs to patterns with one block of equal coordinates is a standard method. V. Cirtoaje and A. Baiesu, *An extension of Jensen's discrete inequality to half convex functions*, J. Inequal. Appl. 2011:101, [doi:10.1186/1029-242X-2011-101](https://doi.org/10.1186/1029-242X-2011-101), treat functions that are convex only on one side of the mean and reduce Jensen's inequality for $n$ variables to the case in which $n-1$ of them are equal. For the question whether the equal split is a minimiser with mean at most $\frac\pi2$, this leads to the same comparison with one large step. V. Cîrtoaje, *The equal variable method*, J. Inequal. Pure Appl. Math. 8 (2007), no. 1, article 15, finds the extreme patterns if a second symmetric sum is prescribed as well.

**Rings of rotors and Josephson junctions.** For phases modulo $2\pi$ the sum of cosines at a fixed total is the classical energy of a ring of Josephson junctions, see G. Rastelli, I. M. Pop and F. W. J. Hekking, *Quantum phase slips in Josephson junction rings*, Phys. Rev. B 87 (2013), 174513, [doi:10.1103/PhysRevB.87.174513](https://doi.org/10.1103/PhysRevB.87.174513), Section III. There the states with equal phase differences are the minima, and one junction winds by almost a full turn while the others adjust. There a phase difference may be negative, and a full turn costs nothing. The condition $x_t\ge0$ and the cap are what produces thresholds here.

**The number $c^\ast$.** The condition $1+\cos c>(\pi-c)\sin c$, which says $c<c^\ast$, also appears as condition (3) in the neighbouring note [Bell scores when every angle has bounded height](height-capped-bell-angles.md). It serves there to bound a sum of cosines from above by its tangent. The number $w^\ast$ is the point where $\frac{\sin^2w}w$ is largest.

**New here**, as far as a short search shows, are the thresholds $\Theta_N$ and the ladder $\tau_k$ with all minimisers of the capped model, the count of half-turns in Theorem 3, the statement that $c^\ast$ is the largest step size below a half-turn for which equal steps are optimal for every $N$ under the cap, the thresholds $\Theta^U_N$ and $\alpha_{N,J}$ with all minimisers of the uncapped model, and the expansions. The methods are elementary, and no claim of priority is made. The theorems of this note are written proofs. They have not been checked by a proof assistant, except for the parts covered by the two linked statements.

## 13. Finite checks

The program [equal-step-law-thresholds.py](equal-step-law-thresholds.py) uses only the Python standard library, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/equal-step-law-thresholds.py
```

It prints one line per check and ends with `51 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 5 seconds of processor time.

Angles and costs are integers in units of $2^{-200}$. A sign counts only if the number exceeds $2^{-140}$, so the printed decimals and the inequalities are certified. On the lattice of multiples of $15^\circ$ the numbers $4\cos x$ lie in $\mathbb Z[\sqrt2,\sqrt3]$, and ties are decided exactly by a bound for the norm. The searches over lattices are complete.

| Section | What is checked | Range |
| --- | --- | --- |
| A | $w^\ast$, $c^\ast$, $\kappa$, the sign of $G$, the tangent line of Lemma 5 | 999 values of $c$; 20 tangents at 121 points |
| B | signs of $D_n$ | $n=2$ at 99 points, $3\le n\le40$ at 200 points |
| B | Lemma 6, strict decrease of $\Theta_n/n$, gaps, table of Section 3 | $n\le400$ |
| B | expansion of Theorem 3.3 | $n\le400$ and $n=10^3,\dots,10^6$ |
| C | which $c_k$ is cheapest; the count of half-turns in Theorem 3.4 | $N\le24$, totals in steps of $4.5^\circ$ and all totals with integer $q$ |
| C | Theorem 1: minimum and exact number of minimisers | $N\le10$, all steps that are multiples of $15^\circ$, all totals |
| C | Theorem 1: minimum | $N\le9$, multiples of $2^\circ$, all totals |
| C | Theorem 1: position of nearly optimal choices | $N=3,4,5$, multiples of $5^\circ$ |
| C | $N_0(c)$ | the six values of Section 3, $c^\ast+0.01$, $c^\ast+0.001$ |
| D | Lemma 3 with its parity condition | sums up to $10\pi$, multiples of $15^\circ$ |
| D | $\Theta^U_N$: table, increase, bound and next term of Theorem 6 | $N\le400$ and $N=10^3,10^4,10^6,10^8$ |
| D | $\alpha_{N,J}$ decreases in $J$ | $N\le30$ |
| D | Theorem 4: minimum and exact number of minimisers | $N\le8$, multiples of $15^\circ$, totals below $2\pi(N+2)$ |
| D | Theorem 4: minimum; Corollary 5.3 | $N\le6$, multiples of $3^\circ$, totals below $2\pi(N+2)$ |
| D | Theorem 4: position of nearly optimal choices | $N=3,4$, multiples of $7.5^\circ$ |
| E | the examples of Section 3; the tie at $\Theta_3$ for $N=3$; the case $N=4$, $\Theta=360^\circ$ with cap | multiples of $15^\circ$ in the last case |

On a lattice with step $h$ the best choice costs at least the true minimum and at most $\frac{Nh^2}8$ more. To see the second bound, round the equal steps of a minimiser down or up to the lattice so that the total is kept, and use $f''\le1$. The program checks both bounds.

The searches do not cover other values of $N$ and $\Theta$, and between the lattice points they show the position of the minimisers only approximately. The general statements, the strict inequalities for all $N$ and the orders of the remainders rest on the written proofs.
