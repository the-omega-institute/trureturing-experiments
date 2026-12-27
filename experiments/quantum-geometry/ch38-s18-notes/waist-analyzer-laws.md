# Analyzers in the plane of the waist: the least separable angle and two mixed readouts

Section 38.18.4 passes the erased exposures of two routes through analyzers in their common plane of motion. This note proves the two sets of constants there: the least error radius of one analyzer, $\frac78c_*^2t^2$ with $c_*=\frac{2m-1}{\sqrt{15/8}-3+4m}$, and the optimal offsets of two mixed analyzers near $45^\circ$. Here $m=\frac1{\sqrt2}$. The program `waist-analyzer-laws.py` checks the constants to 35 digits, runs the exclusion in section 4 and compares with finite routes.

## 1. The scalars and the limit laws

Routes 1 and 2, the end reading $t=(1+\sqrt2)\tan e\sin e$ and the normalized readings $Z_1,Z_2$ are those of [waist-exposure-laws.md](waist-exposure-laws.md). With a fixed gate wiring the exposed vector lies in one plane through the pole, at the angle $2\arctan(tZ_r)$ from it. So the component normal to this plane is always zero, and an analyzer in the plane at the angle $\theta$ from the pole, counted in the direction of the motion, reads
$$\cos\bigl(2\arctan(tZ_r)-\theta\bigr).$$
The exposure time is erased. The error radius is the smallest $\eta$ such that the two laws can become equal when each reading moves by at most $\eta$. It is $\frac12W_\infty$, where $W_\infty$ is the largest difference of the two quantile functions (Lemma 2 there).

The quantile functions of $Z_1$ and $Z_2$ converge uniformly for $e\to0$ to those of the following laws, by the formulas there. For exposures at all zeros up to the height $T$ and $e=\arctan\frac{\log2}T$ the same holds, uniformly in the origins, by Lemma 3 and Theorem 2 there. In the limit

- $Z_1$ has the mass $\frac12$ at $0$ and the density $\frac12$ on $(0,1)$;
- $Z_2$ has the mass $\frac{1-m}2$ at $0$, the density $2m$ on $(0,\frac12)$ and the density $1-m$ on $(\frac12,1)$.

At the rank $\frac12$, $Z_1=0$ and $Z_2=\frac14$. At the rank $\frac{1+m}2$, $Z_1=m$ and $Z_2=\frac12$. The difference is piecewise linear with its corners at these ranks and at $\frac{1-m}2$, so $Z_2-Z_1$ runs over $[\frac12-m,\frac14]$.

For a real $c$ let $D_r^c(q)$ be the quantile function of $|Z_r-c|$ at the rank $q$, continuous from the left.

**Lemma 1.** Let $0\le c\le\frac12$.

(a) $D_1^c(q)=q$ for $q\le c$, $D_1^c(q)=c$ for $c<q\le c+\frac12$, and $D_1^c(q)=2q-1-c$ for $q>c+\frac12$.

(b) The probability $G(s)$ of $|Z_2-c|\le s$ is $4ms$ for $s<c$, $s\le\frac12-c$. It is $\frac{1-m}2+2m(c+s)$ for $c\le s\le\frac12-c$. For $s\ge\frac12-c$ it is $m-2mc+2ms+(1-m)(c+s-\frac12)$ if $s<c$, and $m+(1-m)(c+s)$ if $s\ge c$.

*Proof.* Add the masses in $[c-s,c+s]$. $\square$

## 2. One analyzer

Put $\theta=2ct$. For bounded $c$,
$$\cos\bigl(2\arctan(tZ)-2ct\bigr)=1-2t^2(Z-c)^2+O(t^4).$$
So the error radius divided by $t^2$ converges, uniformly for bounded $c$, to
$$V(c)=\sup_q\bigl|D_1^c(q)^2-D_2^c(q)^2\bigr|.$$

**Theorem 1.** $V$ has its only minimum at $c_*=\frac{2m-1}{\sqrt{15/8}-3+4m}=0.3458311518\ldots$, and $V(c_*)=\frac78c_*^2=0.1046492874\ldots$

*Proof.* Put $c_1=\frac{2m}{4m+1}=0.3694\ldots$, the solution of $\frac c{4m}=\frac12-c$. All bounds below use one rank.

- $c\le0$: here $|Z_r-c|=Z_r+|c|$. The rank $\frac{1+m}2$ gives $V\ge(m+|c|)^2-(\frac12+|c|)^2\ge\frac14$.
- $0\le c\le\frac14$: the same rank has $D_1=m-c$ and $D_2=\frac12-c$. So $V\ge(m-\frac12)(m+\frac12-2c)\ge(m-\frac12)m=0.146\ldots$
- $\frac14\le c<c_*$: the rank $m+2(1-m)c$ has $D_2=c$ and $D_1=h(c):=2m-1+(3-4m)c$. So $V\ge h(c)^2-c^2$. This function is concave. It equals $0.146\ldots$ at $c=\frac14$ and $\frac78c_*^2$ at $c_*$, because $h(c_*)=\sqrt{15/8}\,c_*$. So $V>\frac78c_*^2$.
- $c_*<c\le c_1$: the rank $c$ has $D_1=c$ and $D_2=\frac c{4m}$. So $V\ge c^2(1-\frac1{16m^2})=\frac78c^2>\frac78c_*^2$.
- $c_1\le c\le\frac12$: the same rank has $D_1=c$ and $D_2=s(c):=\frac{3mc+(1-3m)/2}{1+m}$. The function $c^2-s(c)^2$ is concave. It is $\frac78c_1^2=0.119\ldots$ at $c_1$ and $0.164\ldots$ at $\frac12$.
- $\frac12\le c\le1$: the ranks just above $\frac12$ have $D_1=c$. If $c\ge\frac58$, then $|Z_2-c|\le c-\frac14$ holds exactly for $Z_2\ge\frac14$, with the probability $\frac12$. So $D_2=c-\frac14$ at the rank $\frac12$, and $V\ge c^2-(c-\frac14)^2\ge\frac14$. If $c\le\frac58$, then $D_2=\frac{\frac12+(3m-1)(c-\frac12)}{1+m}$ there, and $c^2-D_2^2$ increases from $0.164\ldots$
- $c\ge1$: the rank $\frac12$ of $Z_r$ gives $V\ge c^2-(c-\frac14)^2\ge\frac7{16}$.

*The value at $c=c_*$.* The breakpoints of the ranks are $c$, $4m(\frac12-c)$, $\frac{3m-1}2+2(1-m)c$, $c+\frac12$ and $m+2(1-m)c$, in this order. On $[0,c]$ the difference of the squares is $\frac78q^2$. Up to the third breakpoint $D_1=c$, and $D_2$ increases to $c$. Then both are $c$ up to $c+\frac12$. Up to the last breakpoint $D_2=c$, and $D_1$ increases to $h(c)$, so the difference grows to $\frac78c^2$. For the remaining ranks put $x=1-q\le(1-m)(1-2c)$. Then $D_1=1-c-2x$ and $D_2=1-c-\frac x{1-m}$, so
$$D_1^2-D_2^2=\sqrt2\,x\bigl(2(1-c)-(4+\sqrt2)x\bigr).$$
This increases for $x\le\frac{1-c}{4+\sqrt2}$, and $(1-m)(1-2c_*)=0.0903\ldots$ is smaller than $\frac{1-c_*}{4+\sqrt2}=0.1208\ldots$ So the supremum is $\frac78c_*^2$. $\square$

**Theorem 2.** For $e\to0$ the least error radius over all angles $\theta$ is $\frac78c_*^2t^2(1+o(1))$, for uniform exposures and for exposures at all zeros up to $T$ with $e=\arctan\frac{\log2}T$. Angles that attain it satisfy $\theta=2c_*t+o(t)$ or $\theta=\pi+2c_*t+o(t)$ modulo $2\pi$.

*Proof.* The reversed analyzer changes the sign of all readings, so let $|\theta|\le\frac\pi2$ and $c=\frac\theta{2t}$. All angles $\psi=2\arctan(tZ)$ lie in $[0,2\arctan t]$. If $\theta$ is outside this interval, the reading is a monotone function of $\psi$, and equal ranks of $Z_1$, $Z_2$ can be compared. At the rank $\frac12$ the angles are $\psi_1=o(t)$ and $\psi_2=\frac t2(1+o(1))$. The readings differ by $2\sin\frac{\psi_2-\psi_1}2\,|\sin(\theta-\frac{\psi_1+\psi_2}2)|$, which is at least a constant times $t^2(|c|-1)$ for small $t$. So there is a $C$ such that the error radius is larger than $2V(c_*)t^2$ for $|c|\ge C$. For $|c|\le C$ use the uniform convergence to $V$ and Theorem 1. $\square$

Since $t\sim(1+\sqrt2)e^2$, the least radius is of the order $e^4$. At $\theta=\frac\pi2$ the reading is $\sin(2\arctan(tZ))\approx2tZ$, and the radius is $\frac t4(1+o(1))$, of the order $e^2$.

## 3. Two analyzers, read one at a time, with a common offset

Two orthogonal analyzers stand at $\pm45^\circ$ from the pole and are both turned by $2c_rt$ for route $r$. In each trial a coin that is independent of the exposure time chooses one of them, and the choice is erased. The two possible readings are
$$\cos\bigl(2\arctan(tZ_r)-2c_rt\mp\tfrac\pi4\bigr)=\frac1{\sqrt2}\pm\sqrt2\,t\,(Z_r-c_r)+O(t^2).$$

**Lemma 2.** For a fair coin the error radius divided by $t$ tends to $\frac1{\sqrt2}W(c_1,c_2)$ with $W(c_1,c_2)=\sup_q|D_1^{c_1}(q)-D_2^{c_2}(q)|$.

*Proof.* The limit is $\frac12\sqrt2$ times the distance $W_\infty$ of the laws of $\pm(Z_1-c_1)$ and $\pm(Z_2-c_2)$ with fair signs. The absolute value does not increase distances, so $W_\infty\ge W$. Conversely couple the absolute values by equal ranks and give both the same fair sign. $\square$

**Theorem 3.** $W(c,c)$ has its only minimum at $c_0=\frac{2m-1}{4m-1-\frac1{4m}}=0.2808467957\ldots$, and the limit of the radius divided by $t$ is $\frac1{\sqrt2}\bigl(1-\frac1{4m}\bigr)c_0=0.1283769748\ldots$

*Proof.* The ranks in the proof of Theorem 1 give lower bounds for $W$ as well. For $c\le0$ and $c\ge1$ the rank $\frac12$ gives $\frac14$. For $0\le c\le\frac14$ the bound is $m-\frac12=0.207\ldots$ For $\frac14\le c\le\frac12$ it is $h(c)-c=2m-1-(4m-2)c$, which decreases. For $0\le c\le c_1$ it is $c(1-\frac1{4m})$, which increases. For $c_1\le c\le\frac12$ it is $c-s(c)$, which decreases from $0.238\ldots$ to $0.207\ldots$ For $\frac12\le c\le1$ it is at least $0.207\ldots$ The second and the third function meet at $c_0$ with the value $0.18155\ldots$ So all other $c$ give more. At $c_0$ the order of the breakpoints is the same as before. The difference increases to $c(1-\frac1{4m})$ on $[0,c]$, decreases to $0$, stays there, increases to $h(c)-c$, and decreases linearly to $0$. $\square$

## 4. Separate offsets

**Theorem 4.** $W(x,y)$ has its only minimum at $x=\frac m4=0.1767766952\ldots$, $y=\frac7{16}-\frac m2=0.0839466094\ldots$, and the limit of the radius divided by $t$ is $\frac1{\sqrt2}\bigl(\frac m4-\frac1{16}\bigr)=0.0808058261\ldots$

*Proof.* Put $W_0=\frac m4-\frac1{16}=0.11427\ldots$ and $\kappa=1-\frac1{4m}$.

*The region $0\le x\le\frac m2$, $0\le y\le\frac18+\frac x{4m}$, $x\le4my+\frac{1-m}2$.* Three ranks give, by Lemma 1,

- rank $x$: $D_1^x=x$ and $D_2^y\le\frac x{4m}$, because the probability of $|Z_2-y|\le\frac x{4m}$ is at least $x$. So $W\ge\kappa x$.
- rank $x+\frac12$: $D_1^x=x$ and $D_2^y=\frac14+\frac x{2m}-y$, which lies in $[y,\frac12-y]$. So $W\ge\frac14+\frac x{2m}-x-y$.
- rank $\frac{1+m}2$: $D_1^x=m-x$ and $D_2^y=\frac12-y$. So $W\ge m-\frac12+y-x$.

The mean of the last two bounds is $\frac{m-1/4}2-\kappa x$. So $W\ge\max\bigl(\kappa x,\frac{m-1/4}2-\kappa x\bigr)\ge\frac{m-1/4}4=W_0$. Equality needs $\kappa x=W_0$, that is $x=\frac m4$, and equal second and third bounds, that is $y=\frac7{16}-\frac m2$.

*All other pairs.* $W(x,y)$ is at least the difference of the distances of $x$ and $y$ from $[0,1]$. If one of the two is in $[0,1]$ and the other is farther than $\frac18$ from it, then $W\ge\frac18>W_0$. If both are outside on the same side, $D_1^x-D_2^y$ is a constant plus the quantile difference of $Z_1$ and $Z_2$ up to the sign, so $W\ge\frac12(\frac14+m-\frac12)=0.228\ldots$ If they are outside on opposite sides, one quantile function runs through its law in the reverse order. Between the ranks $0$ and $\frac12$ the difference then changes by $\frac34$, so $W\ge\frac38$. There remains the square $[-\frac14,\frac54]^2$. $W$ changes by at most $|\Delta x|+|\Delta y|$, because $|D_r^c-D_r^{c'}|\le|c-c'|$. The program covers the part of the square outside the region above by rectangles and shows $W>W_0$ on each of them from the value at the centre.

*The value.* At the stated pair the program evaluates $D_1^x-D_2^y$ at both sides of all breakpoints. The function is linear between them, and the supremum is $W_0$. $\square$

## 5. The probability of the choice

Let the coin choose the first analyzer with the probability $w$, the same for both routes and all exposures.

**Theorem 5.** With a common offset and with separate offsets the least limits in Theorems 3 and 4 are attained only for $w=\frac12$.

*Proof.* The limit readings are $S_r=Z_r-c_r$ with the probability $w$ and $S_r=c_r-Z_r$ otherwise. By the absolute value, the distance of the laws of $S_1$ and $S_2$ is at least $W(c_1,c_2)$, and it is continuous in the offsets. Outside every neighbourhood of its minimum $W(x,y)$ is bounded away from the minimum, and so is $W(c,c)$. So a value of $w$ attains the least limit only at the optimal offsets $(x,y)$, which are $(c_0,c_0)$ or the pair of Theorem 4. There $W=\kappa x$. Take a coupling with $|S_1-S_2|\le\kappa x$. If $|S_1|\ge x$, then $|S_2|\ge\frac x{4m}$, and $S_2$ has the same sign as $S_1$. Both events have the probability $1-x$ by Lemma 1, so they are equal up to probability zero. Therefore
$$P(S_1\ge x)=P\bigl(S_2\ge\tfrac x{4m}\bigr).$$
The left side is $\frac12-wx$. With $s=\frac x{4m}\le y$ and $y+s\le\frac12$ the right side is
$$w\Bigl(\frac{1+m}2-2m(y+s)\Bigr)+(1-w)\Bigl(\frac{1-m}2+2m(y-s)\Bigr)=\frac{1-m}2+2my-\frac x2+w\,m(1-4y).$$
Both sides are linear in $w$. For $w=\frac12$ they are equal. The slopes are $-x$ and $m(1-4y)$, which is $-0.280\ldots$ against $-0.087\ldots$ for the common offset and $-0.176\ldots$ against $0.469\ldots$ for the separate ones. So $w=\frac12$. $\square$

First posted as discussion comments on the book repository.
