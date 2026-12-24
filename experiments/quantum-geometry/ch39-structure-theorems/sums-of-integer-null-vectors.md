# In which dimensions is parity the only obstruction to a path of light segments?

An integer displacement in space-time that is laid end to end from integer light segments has an even squared proper time. In three space dimensions this parity condition is also sufficient: every integer displacement inside the future light cone with even squared proper time is such a path. This note answers the question in $d$ space dimensions. Parity is the only obstruction exactly for $d\le6$. In dimension 7 it fails, and the exceptions are the integer Lorentz images of the single vector $(3;1,1,1,1,1,1,1)$. The number of orbits of exceptions does not simply grow with the dimension: it is 1, 2, infinite, 1 and 3 for $d=7,8,9,10,11$, at least 4 for every $d\ge12$, and infinite for every $d\ge9$ with $d\equiv1$ modulo 8. The results for $d\le9$, the lower bounds and the infinite families are proved by hand. The exact answers for $d=10$ and $d=11$ use a finite list of explicit decompositions that a program finds and checks.

## 1. The question

[Section 39.20.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md) of *Geometric Intuition for Quantum Computing* compares a light ray with a light clock. It assigns to an integer displacement $(\Delta t,\Delta x,\Delta y,\Delta z)$ the number $\Delta\tau^2=\Delta t^2-\Delta x^2-\Delta y^2-\Delta z^2$. A *null leg* is an integer displacement with $\Delta\tau^2=0$. Every null leg satisfies $\Delta t\equiv\Delta x+\Delta y+\Delta z$ modulo 2, and this congruence survives when legs are joined. The book then states the converse:

> In three space dimensions parity is also the only obstruction inside the light cone: an integer displacement with $\Delta t>0$ and $\Delta\tau^2\ge0$ can be laid end to end from future-pointing integer null legs if and only if $\Delta\tau^2$ is even.

Its proof lowers $\Delta t$ step by step with a reflection due to Coxeter until the displacement is a sum of unit light steps along the axes. The sentence raises two questions. Is the number of space dimensions essential, and if so, from which dimension on is parity not enough? And what do the displacements look like that pass the parity test and still are not paths of light segments?

## 2. Definitions

Let $d\ge1$. Vectors of $\mathbb Z^{1+d}$ are written $v=(t;x)=(v_0;v_1,\dots,v_d)$ with time coordinate $t=v_0$ and space part $x$. Put

$$
B(u,w)=u_0w_0-\sum_{i=1}^{d}u_iw_i,\qquad Q(v)=B(v,v)=t^2-\lvert x\rvert^2 .
$$

The number $Q(v)$ is called the *norm* of $v$. The symbol $b^k$ inside a vector means $k$ entries equal to $b$, and trailing zeros may be omitted when the dimension is clear. So $(3;1^7)$ in dimension 9 is $(3;1,1,1,1,1,1,1,0,0)$. We use the following sets.

- $F_d=\lbrace v\in\mathbb Z^{1+d}:v_0>0,\ Q(v)\ge0\rbrace$, the *future* vectors.
- $N_d=\lbrace n\in F_d:Q(n)=0\rbrace$, the future null vectors. These are the light segments.
- $M_d$, the set of all sums $n_1+\dots+n_k$ with $k\ge1$ and $n_i\in N_d$. These are the displacements of paths of light segments.
- $E_d=\lbrace v\in F_d:Q(v)\text{ is even}\rbrace$, the *even* future vectors.

The elements of $E_d\setminus M_d$ are called *exceptions*. Let $O_d^+$ be the group of all invertible integer matrices $h$ with $Q(hv)=Q(v)$ for all $v$ and $h(F_d)=F_d$, the integral Lorentz group that keeps the direction of time. An integer vector is *characteristic* if all its coordinates are odd.

The following vectors describe the reduction chamber below:

$$
g_0=(1;0),\qquad g_1=(1;1),\qquad g_2=(2;1^2),\qquad g_k=(3;1^k)\quad(3\le k\le d).
$$

Their norms are $1,0,2$ and $Q(g_k)=9-k$ for $k\ge3$.

## 3. Results

**Theorem 1 (when parity is enough).**

- (a) $M_d\subseteq E_d$ for every $d\ge1$.
- (b) $M_d=E_d$ if and only if $d\le6$.
- (c) For every $d\ge7$ the vector $(3;1^7,0^{d-7})$ is an exception. It has norm 2.

**Theorem 2 (dimensions 7, 8 and 9).**

- (a) $E_7\setminus M_7=\lbrace v\in F_7:Q(v)=2\text{, all eight coordinates odd}\rbrace$. This is the single orbit $O_7^+(3;1^7)$.
- (b) $E_8\setminus M_8$ is the disjoint union of the two orbits $O_8^+(3;1^7,0)$, of norm 2, and $O_8^+(6;2^8)$, of norm 4. The second orbit is $\lbrace v\in F_8:Q(v)=4\text{, all nine coordinates}\equiv2\bmod4\rbrace$. Moreover, $v\in E_8$ is an exception if and only if $Q(v)>0$ and $B(c,v)=2$ for some characteristic $c\in F_8$ with $Q(c)=1$.
- (c) $E_9\setminus M_9$ is the disjoint union of the orbits of $v_k=(3+3k;(1+k)^7,k,k)$ for $k=0,1,2,\dots$. Here $Q(v_k)=2+4k$, so there are infinitely many orbits. Moreover, $v\in E_9$ is an exception if and only if $Q(v)\equiv2\bmod4$ and $B(c,v)=2$ for some characteristic $c\in N_9$.

**Theorem 3 (dimensions 10 and 11, with a finite computer check).**

- (a) $E_{10}\setminus M_{10}=O_{10}^+(3;1^7,0^3)$, a single orbit.
- (b) $E_{11}\setminus M_{11}$ is the disjoint union of the three orbits of $(3;1^7,0^4)$, $(4;2,1^{10})$ and $(5;3,1^{10})$. Their norms are 2, 2 and 6.

**Theorem 4 (higher dimensions).**

- (a) If $d\ge9$ and $d\equiv1\bmod8$, then $E_d\setminus M_d$ contains infinitely many $O_d^+$-orbits.
- (b) For every $d\ge11$ the vectors $p=(4;2,1^{10},0^{d-11})$ of norm 2 and $q=(5;3,1^{10},0^{d-11})$ of norm 6 are exceptions, and for every $d\ge12$ so is $r=(4;1^{12},0^{d-12})$ of norm 4. The vector $p$ is not in the orbit of $(3;1^7,0^{d-7})$. So there are at least 3 orbits of exceptions for $d=11$ and at least 4 for every $d\ge12$.

| $d$ | orbits of exceptions | proof |
| --- | --- | --- |
| 1 to 6 | 0 | by hand |
| 7 | 1 | by hand |
| 8 | 2 | by hand |
| 9 | infinitely many, listed | by hand |
| 10 | 1 | by hand and finite check |
| 11 | 3 | by hand and finite check |
| $\ge12$ | at least 4 | by hand |
| $\ge9$, $\equiv1\bmod8$ | infinitely many | by hand |

The classification for $d\ge12$ is open. So is the question whether the number of orbits is finite for a given $d\ge12$ with $d\not\equiv1\bmod8$.

**The idea.** Reflections of the integral Lorentz group lower the time coordinate until a vector is a nonnegative integer combination of $g_0,\dots,g_d$. For small $d$ each of these building blocks splits into light segments, or two of them do so together. The first block that resists is $g_7=(3;1^7)$. Every light segment $n$ has $B(g_7,n)\ge2$: in dimension 7 this number is positive and even, and in higher dimensions a short estimate excludes the value 1. For a path from the origin to $g_7$ these numbers add up to $B(g_7,g_7)=2$. This leaves room for one segment only, and $g_7$ itself is not null. The same mechanism, a characteristic vector $c$ with $B(c,v)=2$, produces all exceptions in dimensions 8 and 9.

## 4. The light cone

**Lemma 5.**

- (a) Let $u=(u_0;x)$ and $w=(w_0;y)$ be real vectors with $u_0,w_0>0$ and $Q(u),Q(w)\ge0$. Then $B(u,w)\ge0$. If $Q(u)>0$, then $B(u,w)>0$. If $Q(u)=Q(w)=0$ and $B(u,w)=0$, then $w$ is a positive multiple of $u$.
- (b) The sum of two future vectors is a future vector.
- (c) For integer $v$ we have $Q(v)\equiv v_0+v_1+\dots+v_d\bmod2$. If $c$ is characteristic, then $B(c,w)\equiv Q(w)\bmod2$ for every integer vector $w$. Conversely, an integer vector $c$ with this property is characteristic.

*Proof.* (a) By Cauchy–Schwarz, $B(u,w)\ge u_0w_0-\lvert x\rvert\lvert y\rvert\ge0$, because $\lvert x\rvert\le u_0$ and $\lvert y\rvert\le w_0$. If $Q(u)>0$, then $\lvert x\rvert\lt u_0$ and the second inequality is strict. In the last case $\lvert x\rvert=u_0$, $\lvert y\rvert=w_0$ and $x\cdot y=\lvert x\rvert\lvert y\rvert$. So $y$ is a nonnegative multiple of $x\ne0$, namely $y=(w_0/u_0)x$, and $w=(w_0/u_0)u$.

(b) $Q(u+w)=Q(u)+2B(u,w)+Q(w)\ge0$.

(c) Modulo 2 we have $a^2\equiv a\equiv-a$. So $Q(v)\equiv\sum_iv_i$, and $B(c,w)\equiv\sum_ic_iw_i\equiv\sum_iw_i$ if all $c_i$ are odd. For the converse take for $w$ the standard basis vectors. They have norm $\pm1$, so each $c_i$ is odd. ∎

**Proof of Theorem 1(a).** Let $v=n_1+\dots+n_k$ with $n_i\in N_d$. By Lemma 5(b) $v\in F_d$, and $Q(v)=2\sum_{i\lt j}B(n_i,n_j)$ is even. ∎

**Lemma 6.** Let $v\in F_d$ with $Q(v)>0$.

- (a) If $v=n_1+\dots+n_k$ with $n_i\in N_d$, then $k\ge2$, every $B(v,n_i)$ is a positive integer, and $\sum_iB(v,n_i)=Q(v)$.
- (b) If $Q(v)=2$, then $v\in M_d$ if and only if some $n\in N_d$ has $B(v,n)=1$. In this case $v-n\in N_d$.
- (c) $v\in M_d$ if and only if $v-n\in M_d$ for some $n\in N_d$ with $n_0\lt v_0$ and $B(v,n)\le Q(v)/2$.

*Proof.* (a) $k=1$ would give $Q(v)=0$. Positivity is Lemma 5(a), and the sum is $B(v,v)$.

(b) If $v\in M_d$, then by (a) the number 2 is a sum of $k\ge2$ positive integers. So $k=2$ and $B(v,n_1)=1$. Conversely, let $B(v,n)=1$ and $w=v-n$. Then $Q(w)=2-2=0$ and $B(w,n)=1$, so $w\ne0$ and hence $w_0\ne0$. If $w_0\lt0$, then $-w\in N_d$ and $B(-w,n)=-1$ contradicts Lemma 5(a). So $w\in N_d$ and $v=n+w$.

(c) In a decomposition of $v$ the smallest of the numbers $B(v,n_i)$ is at most $Q(v)/k\le Q(v)/2$. Take this $n_i$ for $n$. The rest is a nonempty sum of future null vectors, so it lies in $M_d$ and has positive time coordinate. The converse is clear. ∎

Part (c) is an exact recursion: the time coordinate decreases, and for given $v$ there are finitely many $n$. The program uses it for its searches. The proofs below do not use it.

## 5. Reflections, descent and the chamber

For an integer vector $\rho$ with $Q(\rho)=-1$ or $-2$, the reflection $v\mapsto v-\frac{2B(v,\rho)}{Q(\rho)}\rho$ is an integer matrix, preserves $Q$ and is its own inverse. We use four of them:

| name | dimension | $\rho$ | $Q(\rho)$ | image of $v=(t;x)$ | new time coordinate |
| --- | --- | --- | --- | --- | --- |
| $R_0$ | $d=2$ | $(1;1^2)$ | $-1$ | $v+2B(v,\rho)\rho$ | $3t-2(x_1+x_2)$ |
| $R_1$ | $d\ge3$ | $(1;1^3)$ | $-2$ | $v+B(v,\rho)\rho$ | $2t-(x_1+x_2+x_3)$ |
| $R_2$ | $d=10$ | $(3;1^{10})$ | $-1$ | $v+2B(v,\rho)\rho$ | $19t-6\sum x_i$ |
| $R_\gamma$ | $d=11$ | $(3;1^{11})$ | $-2$ | $v+B(v,\rho)\rho$ | $10t-3\sum x_i$ |

For $d=3$ the map $R_1$ is Coxeter's reflection: it adds $t-x_1-x_2-x_3$ to all four coordinates.

**Lemma 7.** The permutations and sign changes of the space coordinates and the reflections of the table belong to $O_d^+$. Every $h\in O_d^+$ maps each of the sets $N_d$, $E_d$, $M_d$ and the set of characteristic vectors onto itself. So the set of exceptions is a union of $O_d^+$-orbits.

*Proof.* Signed permutations of the space coordinates do not change $t$. For the reflections and $v\in F_d$ we use $\lvert x\rvert\le t$ and Cauchy–Schwarz. The new time coordinates are at least $(3-2\sqrt2)t$, $(2-\sqrt3)t$, $(19-6\sqrt{10})t$ and $(10-3\sqrt{11})t$. All are positive, since $6\sqrt{10}=\sqrt{360}\lt19$ and $3\sqrt{11}=\sqrt{99}\lt10$. As $Q$ is preserved, the reflections map $F_d$ into itself, and onto itself because they are involutions. An element $h$ of $O_d^+$ is additive and preserves $F_d$ and $Q$, so it maps $N_d$, $E_d$ and $M_d$ onto themselves. By Lemma 5(c), $c$ is characteristic exactly if $B(c,w)\equiv Q(w)$ modulo 2 for all $w$, and this property is preserved because $B(hc,w)=B(c,h^{-1}w)$. ∎

**Lemma 8 (descent).** Let $d\ge2$. Every $v\in F_d$ is carried by an element of $O_d^+$ to an integer point of $C_d$, where

$$
C_2=\lbrace x_1\ge x_2\ge0,\ t\ge x_1+x_2\rbrace,\qquad C_d=\lbrace x_1\ge x_2\ge\dots\ge x_d\ge0,\ t\ge x_1+x_2+x_3\rbrace\quad(d\ge3).
$$

For $d=10$ and $d=11$ it can even be carried to an integer point of $P_d=C_d\cap\lbrace3t\ge x_1+\dots+x_d\rbrace$.

*Proof.* Use a signed permutation to reach $x_1\ge\dots\ge x_d\ge0$. If an inequality of the chamber that involves $t$ fails, apply the matching reflection. The table shows that $t$ decreases: for $R_1$ by $x_1+x_2+x_3-t$, for $R_0$ by $2(x_1+x_2-t)$, for $R_2$ by $6(\sum x_i-3t)$ and for $R_\gamma$ by $3(\sum x_i-3t)$. Repeat. By Lemma 7 the time coordinate remains a positive integer, so the process stops, and it stops at a point of the stated set. ∎

We do not need to know whether two points of the chamber can lie in the same orbit.

**Lemma 9 (chamber coordinates).** Let $d\ge3$. The integer points of $C_d$ are exactly the vectors $\sum_{k=0}^da_kg_k$ with integers $a_k\ge0$, and the $a_k$ are determined by $v$:

$$
a_0=t-x_1-x_2-x_3,\qquad a_k=x_k-x_{k+1}\quad(1\le k\lt d),\qquad a_d=x_d .
$$

For $d=2$ the same holds with $a_0=t-x_1-x_2$, $a_1=x_1-x_2$, $a_2=x_2$.

*Proof.* The inequalities of $C_d$ say $a_k\ge0$. The $j$-th space coordinate of $\sum a_kg_k$ is $\sum_{k\ge j}a_k=x_j$. Its time coordinate for $d\ge3$ is $a_0+a_1+2a_2+3\sum_{k\ge3}a_k=(t-x_1-x_2-x_3)+(x_1-x_2)+2(x_2-x_3)+3x_3=t$. For $d=2$ it is $a_0+a_1+2a_2=t$. ∎

**Parity of the $g_k$.** By Lemma 5(c) the parity of $Q$ is additive. We call $g_k$ even or odd according to the parity of $Q(g_k)$. So $g_0,g_4,g_6,g_8,g_{10}$ are odd and $g_1,g_2,g_3,g_5,g_7,g_9,g_{11}$ are even. A sum of vectors $g_k$ is even if and only if the number of its odd summands is even.

In the next sections a *combination* of $g_0,\dots,g_m$ is a sum $\sum a_kg_k$ with integers $a_k\ge0$. If a vector of $\mathbb Z^{1+d}$ is a sum of future null vectors, it remains one after appending zeros. So a decomposition found in dimension $d$ is valid in every larger dimension.

## 6. Dimensions up to 6

The vector $\nu=(2;1^4)$ is null, and

$$
g_4=\nu+g_0 . \tag{R}
$$

**Table I.** All summands are future null vectors.

| vector | decomposition |
| --- | --- |
| $g_1=(1;1)$ | $(1;1)$ |
| $g_2=(2;1^2)$ | $(1;1)+(1;0,1)$ |
| $g_3=(3;1^3)$ | $(1;1)+(1;0,1)+(1;0^2,1)$ |
| $g_5=(3;1^5)$ | $(1;1)+(2;0,1^4)$ |
| $2g_0=(2;0)$ | $(1;1)+(1;-1)$ |
| $g_0+g_6=(4;1^6)$ | $(1;1)+(1;0,1)+(2;0^2,1^4)$ |
| $2g_6=(6;2^6)$ | $(2;1^4)+(2;0^2,1^4)+(2;1^2,0^2,1^2)$ |

By (R), $g_0+g_4=\nu+2g_0$, $2g_4=2\nu+2g_0$ and $g_4+g_6=\nu+(g_0+g_6)$. So $y+z\in M_d$ for any two $y,z\in\lbrace g_0,g_4,g_6\rbrace$, equal or not.

**Proposition 10.** Let $d\ge3$ and $m=\min(d,6)$. Every nonzero even combination of $g_0,\dots,g_m$ lies in $M_d$.

*Proof.* The even summands $g_1,g_2,g_3,g_5$ lie in $M_d$. The number of odd summands, taken from $g_0,g_4,g_6$, is even. Group them into pairs. Each pair lies in $M_d$. ∎

**Proof of Theorem 1(b), the case $d\le6$.** For $d=1$ let $v=(t;x)\in E_1$. Then $\frac{t+x}2$ and $\frac{t-x}2$ are nonnegative integers, not both 0, and $v=\frac{t+x}2(1;1)+\frac{t-x}2(1;-1)$.

For $d=2$ Lemmas 7, 8 and 9 allow us to assume $v=a_0g_0+a_1g_1+a_2g_2$. Since $g_0$ is odd and $g_1,g_2$ are even, $a_0$ is even. The vectors $2g_0$, $g_1$ and $g_2$ lie in $M_2$ by Table I.

For $3\le d\le6$ Lemmas 7, 8 and 9 allow us to assume that $v$ is a nonzero even combination of $g_0,\dots,g_d$. Proposition 10 applies. ∎

For $d=3$ this is the argument of the book.

## 7. The obstructions

**Proposition 11.** For $d\ge7$ the vector $w=(3;1^7,0^{d-7})$ is an exception.

*Proof.* $Q(w)=2$. By Lemma 6(b) we have to show that no $n\in N_d$ has $B(w,n)=1$. Write $n=(n_0;y,z)$ with $y\in\mathbb Z^7$ and $z\in\mathbb Z^{d-7}$ and suppose $3n_0-\sum y_i=1$. Modulo 2 this gives $1\equiv n_0^2-\lvert y\rvert^2=\lvert z\rvert^2$, so $\lvert z\rvert^2\ge1$. By Cauchy–Schwarz $(3n_0-1)^2=(\sum y_i)^2\le7\lvert y\rvert^2=7(n_0^2-\lvert z\rvert^2)\le7n_0^2-7$. So $n_0^2-3n_0+4\le0$. This is impossible, since $n_0^2-3n_0+4=(n_0-\frac32)^2+\frac74$. ∎

This proves Theorem 1(c) and the missing half of Theorem 1(b).

**Lemma 12 (characteristic obstruction).** Let $c\in F_d$ be characteristic. For $n\in N_d$ the number $B(c,n)$ is even and nonnegative. Let $v\in E_d$ with $Q(v)>0$ and $B(c,v)=2$. Then $v$ is an exception in each of these cases:

- (i) $Q(c)>0$;
- (ii) $Q(c)=0$ and $Q(v)\equiv2\bmod4$.

*Proof.* The first statement follows from Lemma 5(c) and (a). Suppose $v=n_1+\dots+n_k$ with $n_i\in N_d$. The numbers $B(c,n_i)$ are even, nonnegative and have sum 2. So one of them, say $B(c,n_1)$, is 2 and the others are 0.

(i) By Lemma 5(a) none of these numbers is 0. So $k=1$ and $Q(v)=0$, a contradiction.

(ii) By Lemma 5(a) the vectors $n_2,\dots,n_k$ are positive real multiples of $c$. Write $c=gc'$ with a positive integer $g$ and a vector $c'$ whose coordinates have greatest common divisor 1. An integer vector that is a real multiple of $c'$ is an integer multiple of $c'$. So $v=n_1+mc'$ with an integer $m\ge0$. The number $g$ is odd, because the coordinates of $c$ are odd, and $g\cdot B(c',v)=2$. So $g=1$ and $c'=c$. Now $0=Q(n_1)=Q(v-mc)=Q(v)-2mB(c,v)=Q(v)-4m$. This contradicts $Q(v)\equiv2\bmod4$. ∎

**Applications.**

- $d=7$: let $v\in F_7$ be characteristic with $Q(v)=2$. With $c=v$, case (i) shows that $v$ is an exception.
- $d=8$: let $v\in F_8$ have norm 4 and all coordinates $\equiv2\bmod4$. Then $c=v/2$ is characteristic, $Q(c)=1$ and $B(c,v)=2$. By case (i) $v$ is an exception. An example is $(6;2^8)=2g_8$.
- $d=9$: the vector $c=g_9=(3;1^9)$ is null and characteristic. For $v_k=g_7+kg_9$ we have $B(c,v_k)=B(g_9,g_7)=9-7=2$ and $Q(v_k)=2+4k$. By case (ii) $v_k$ is an exception for every $k\ge0$.

## 8. Dimension 7

**Table II.** All summands are future null vectors in $\mathbb Z^{1+7}$.

| vector | decomposition |
| --- | --- |
| $g_1+g_7=(4;2,1^6)$ | $(2;1^4)+(2;1,0^3,1^3)$ |
| $g_2+g_7=(5;2^2,1^5)$ | $(2;1^4)+(1;1)+(2;0,1,0^2,1^3)$ |
| $g_3+g_7=(6;2^3,1^4)$ | $(2;1^4)+(1;1)+(1;0,1)+(2;0^2,1,0,1^3)$ |
| $g_5+g_7=(6;2^5,1^2)$ | $(2;1^4)+(2;1^3,0,1)+(2;0^3,1^4)$ |
| $2g_7=(6;2^7)$ | $(3;2,1^5,0)+(3;0,1^5,2)$ |
| $3g_7=(9;3^7)$ | $(1;1)+(3;0,2,1^5)+(5;2,1,2^5)$ |
| $2g_0+g_7=(5;1^7)$ | $(1;1)+(1;0^6,-1)+(3;0,1^5,2)$ |
| $g_0+g_6+g_7=(7;2^6,1)$ | $(2;0^6,2)+(5;2^6,-1)$ |
| $2g_6+g_7=(9;3^6,1)$ | $(1;1)+(1;0^6,1)+(7;2,3^5,0)$ |

With (R) this gives $g_7+y+z\in M_7$ for any two $y,z\in\lbrace g_0,g_4,g_6\rbrace$.

**Proposition 13.** Let $d\ge7$. Every nonzero even combination of $g_0,\dots,g_7$ except $g_7$ itself lies in $M_d$.

*Proof.* Let $v=b+ag_7$ with a combination $b$ of $g_0,\dots,g_6$. Since $g_7$ is even, $b$ is even. By Proposition 10 $b=0$ or $b\in M_d$.

- If $a$ is even, then $ag_7$ is a multiple of $2g_7\in M_d$. So $v\in M_d$.
- If $a$ is odd and $b=0$, then $a\ge3$, because $v\ne g_7$. So $v=3g_7+\frac{a-3}2\cdot2g_7\in M_d$.
- If $a$ is odd and $b\ne0$, it suffices to show $g_7+b\in M_d$, because $(a-1)g_7$ is 0 or in $M_d$. If $b$ contains one of the even summands $x\in\lbrace g_1,g_2,g_3,g_5\rbrace$, then $g_7+b=(g_7+x)+(b-x)$, and $b-x$ is 0 or in $M_d$ by Proposition 10. Otherwise $b$ contains at least two summands $y,z$ from $g_0,g_4,g_6$, and $g_7+b=(g_7+y+z)+(b-y-z)$ with $b-y-z$ equal to 0 or in $M_d$. ∎

**Proof of Theorem 2(a).** Let $v$ be an exception in dimension 7. By Lemmas 7, 8 and 9 it lies in the orbit of an exception that is a combination of $g_0,\dots,g_7$. By Proposition 13 this is $g_7$. So $E_7\setminus M_7\subseteq O_7^+g_7$. The vector $g_7$ is characteristic and has norm 2, and by Lemma 7 so has every vector in its orbit. By Section 7 every characteristic vector of norm 2 in $F_7$ is an exception. So the three sets are equal. ∎

## 9. Dimension 8

**Table III.** All summands are future null vectors in $\mathbb Z^{1+8}$.

| vector | decomposition |
| --- | --- |
| $4g_8=(12;4^8)$ | $(1;1)+(11;3,4^7)$ |
| $6g_8=(18;6^8)$ | $(1;1)+(7;1,3^4,2^3)+(10;4,3^4,4^3)$ |
| $g_7+2g_8=(9;3^7,2)$ | $(1;0^7,1)+(8;3^7,1)$ |
| $g_7+4g_8=(15;5^7,4)$ | $(1;1)+(3;0,2,1^5)+(11;4,3,4^6)$ |
| $g_1+2g_8=(7;3,2^7)$ | $(2;0,1^4)+(5;3,1^4,2^3)$ |
| $g_2+2g_8=(8;3^2,2^6)$ | $(1;0,-1)+(7;3,4,2^6)$ |
| $g_3+2g_8=(9;3^3,2^5)$ | $(2;1^2,-1,0^4,-1)+(7;2^2,4,2^4,3)$ |
| $g_5+2g_8=(9;3^5,2^3)$ | $(1;0^4,-1)+(8;3^4,4,2^3)$ |
| $2g_7+2g_8=(12;4^7,2)$ | $(1;0^7,-1)+(11;4^7,3)$ |
| $g_0+g_8=(4;1^8)$ | $(2;1^4)+(2;0^4,1^4)$ |
| $g_6+g_8=(6;2^6,1^2)$ | $(1;0^6,1)+(5;2^6,0,1)$ |
| $g_0+g_7+g_8=(7;2^7,1)$ | $(2;2)+(5;0,2^6,1)$ |
| $g_6+g_7+g_8=(9;3^6,2,1)$ | $(1;0^6,-1)+(8;3^7,1)$ |
| $g_0+3g_8=(10;3^8)$ | $(2;2)+(8;1,3^7)$ |
| $g_6+3g_8=(12;4^6,3^2)$ | $(1;0^7,-1)+(11;4^6,3,4)$ |

By (R) the vectors $g_4+g_8$, $g_4+g_7+g_8$ and $g_4+3g_8$ arise by adding $\nu$ to the vectors with $g_0$ in place of $g_4$. So for every $y\in\lbrace g_0,g_4,g_6\rbrace$ the vectors $y+g_8$, $y+g_7+g_8$ and $y+3g_8$ lie in $M_8$. Every even integer $\ge4$ has the form $4i+6j$ with integers $i,j\ge0$. So $2mg_8\in M_8$ for all $m\ge2$.

**Proposition 14.** Let $d\ge8$. Every nonzero even combination of $g_0,\dots,g_8$ except $g_7$ and $2g_8$ lies in $M_d$.

*Proof.* Let $v=b+ag_8$ with a combination $b$ of $g_0,\dots,g_7$. By Proposition 13 an even $b$ is 0, equal to $g_7$, or in $M_d$. Recall that $g_8$ is odd.

*Case A: $a=0$.* This is Proposition 13.

*Case B: $a\ge4$ is even.* Then $b$ is even and $ag_8\in M_d$. So $v\in M_d$ unless $b=g_7$. If $b=g_7$ and $a=4$, use Table III. If $b=g_7$ and $a\ge6$, write $v=(g_7+2g_8)+(a-2)g_8$ with $a-2\ge4$.

*Case C: $a=2$.* Then $b$ is even, and $b\ne0$ because $v\ne2g_8$. If $b=g_7$, use Table III. Otherwise there are two possibilities.

- (C1) $b$ contains an even summand $x\in\lbrace g_1,g_2,g_3,g_5,g_7\rbrace$. By Table III $x+2g_8\in M_d$. The combination $b'=b-x$ is even. If $b'=0$ or $b'\in M_d$, then $v=(x+2g_8)+b'\in M_d$. If $b'=g_7$ and $x\ne g_7$, then $v=(g_7+2g_8)+x$ and $x\in M_d$. If $b'=x=g_7$, then $v=2g_7+2g_8$ is in Table III.
- (C2) All summands of $b$ are taken from $g_0,g_4,g_6$. There are at least two of them, say $y$ and $z$. Then $v=(y+g_8)+(z+g_8)+(b-y-z)$, where $b-y-z$ is 0 or in $M_d$ by Proposition 10.

*Case D: $a$ is odd.* Then $b$ is odd and contains a summand $y\in\lbrace g_0,g_4,g_6\rbrace$. The combination $b'=b-y$ is even. Let $a=1$. If $b'=0$ or $b'\in M_d$, then $v=(y+g_8)+b'\in M_d$. If $b'=g_7$, then $v=y+g_7+g_8\in M_d$. Let $a\ge3$ and $w=b'+(a-1)g_8$, so that $v=(y+g_8)+w$. By Cases B and C $w\in M_d$ unless $w=2g_8$. In that case $v=y+3g_8\in M_d$. ∎

**Proof of Theorem 2(b).** By Lemmas 7, 8, 9 and Proposition 14 every exception in dimension 8 lies in the orbit of $g_7$ or of $2g_8=(6;2^8)$. Both are exceptions by Section 7. The orbits are different because the norms are 2 and 4.

Let $Z=\lbrace v\in F_8:Q(v)=4\text{, all coordinates}\equiv2\bmod4\rbrace$. It consists of the vectors $2c$ with a characteristic $c\in F_8$ of norm 1. By Lemma 7 $O_8^+$ maps $Z$ to itself, so $O_8^+(2g_8)\subseteq Z$. By Section 7 every element of $Z$ is an exception, and since its norm is 4 it lies in the orbit of $2g_8$. So the two sets are equal.

For the last statement, Lemma 12(i) shows that every $v$ with such a $c$ is an exception. Conversely, let $v$ be an exception. Then $v=hg_7$ or $v=h(2g_8)$ with $h\in O_8^+$. In both cases $c=hg_8$ is characteristic, lies in $F_8$, has $Q(c)=1$ and satisfies $B(c,v)=2$, because $B(g_8,g_7)=9-7=2$ and $B(g_8,2g_8)=2$. ∎

## 10. Dimension 9

Here $g_9=(3;1^9)$ is null, so $g_9\in N_9$. Moreover

$$
2g_8=(6;2^8,0)=(3;1^9)+(3;1^8,-1)\in M_9 .
$$

**Proposition 15.** The nonzero even combinations of $g_0,\dots,g_9$ that do not lie in $M_9$ are exactly the vectors $g_7+kg_9$ with $k\ge0$.

*Proof.* Let $v=b+kg_9$ with a combination $b$ of $g_0,\dots,g_8$. Since $g_9$ is even, $b$ is even. If $b=0$, then $k\ge1$ and $v\in M_9$. If $b\ne0$ and $b\ne g_7$, then $b\in M_9$ by Proposition 14 and the identity for $2g_8$, so $v\in M_9$. If $b=g_7$, then $v=v_k$ is an exception by Section 7. ∎

**Proof of Theorem 2(c).** By Lemmas 7, 8, 9 and Proposition 15 the exceptions are the vectors in the orbits of $v_k=g_7+kg_9=(3+3k;(1+k)^7,k,k)$. The orbits are different because $Q(v_k)=2+4k$. If $Q(v)\equiv2\bmod4$ and $B(c,v)=2$ for a characteristic $c\in N_9$, then $v$ is an exception by Lemma 12(ii). Conversely, for $v=hv_k$ with $h\in O_9^+$ take $c=hg_9$. ∎

## 11. Higher dimensions

**Proof of Theorem 4(a).** Let $d\equiv1\bmod8$ and $d\ge9$. Let $t$ be the least odd integer with $t^2\ge d$. Then $t\ge3$, and $(t-2)^2\lt d$ gives $t^2\lt d+4\sqrt d+4$. Odd squares are $\equiv1\bmod8$, so $a=(t^2-d)/8$ is an integer, and

$$
0\le a\lt\frac{\sqrt d+1}2\le d-2 .
$$

Put $c=(t;3^a,1^{d-a})$. Then $Q(c)=t^2-9a-(d-a)=t^2-d-8a=0$. So $c\in N_d$ is characteristic, and at least two of its space coordinates are 1. Let $w$ arise from $c$ by lowering two such coordinates to 0. Then $Q(w)=Q(c)+2=2$, and $B(c,w)=Q(c)+1+1=2$. For $k\ge0$ let $v_k=w+kc$. Its time coordinate is $(1+k)t>0$, and

$$
Q(v_k)=2+4k,\qquad B(c,v_k)=2 .
$$

By Lemma 12(ii) every $v_k$ is an exception. Their norms are different, so they lie in different orbits. ∎

For $d=9$ this is the family of Theorem 2(c). For $d=17$ it starts with $(5;3,1^{14},0^2)$ and for $d=25$ with $(5;1^{23},0^2)$.

**Proposition 16.**

- (a) For $d\ge11$ the vector $p=(4;2,1^{10},0^{d-11})$ is an exception with $Q(p)=2$.
- (b) For $d\ge11$ the vector $q=(5;3,1^{10},0^{d-11})$ is an exception with $Q(q)=6$.
- (c) For $d\ge12$ the vector $r=(4;1^{12},0^{d-12})$ is an exception with $Q(r)=4$.

*Proof.* The norms are $16-4-10$, $25-9-10$ and $16-12$. Let $n=(n_0;y)\in N_d$. Integers satisfy $\lvert y_j\rvert\le y_j^2$.

(a) By Lemma 6(b) we have to exclude $B(p,n)=1$. This equation reads $X=4n_0-1$ with $X=2y_1+y_2+\dots+y_{11}$. By Cauchy–Schwarz $X\le\sqrt{14}\thinspace n_0$, so $(4-\sqrt{14})n_0\le1$ and $n_0\le3$. On the other hand $X\le2\lvert y_1\rvert+n_0^2-y_1^2\le n_0^2+1$. For $n_0=1,2,3$ this bound is $2,5,10$, but $4n_0-1$ is $3,7,11$.

(b) Suppose $q=n_1+\dots+n_k$ with $n_i\in N_d$. By Lemma 6(a) $k\ge2$ and $\sum_iB(q,n_i)=6$. The time coordinates of the $n_i$ have sum 5, so each of them is at most 4. We claim that every $n\in N_d$ with $n_0\le4$ has

$$
n=(1;1)\ \text{and}\ B(q,n)=2,\qquad\text{or}\qquad B(q,n)\ge4 .
$$

We have $B(q,n)=5n_0-X$ with $X=3y_1+y_2+\dots+y_{11}$. For $n_0=1$ one coordinate of $y$ is $\pm1$ and the others are 0. So $X=3$ for $n=(1;1)$ and $X\le1$ otherwise. For $n_0\ge2$ put $s=\lvert y_1\rvert$ and $m=n_0^2-s^2$. Then $y_2+\dots+y_{11}\le\min(m,\sqrt{10m})$ and $X\le3s+\min(m,\lfloor\sqrt{10m}\rfloor)$. The values of this bound are:

| $n_0$ | $s=0$ | $s=1$ | $s=2$ | $s=3$ | $s=4$ | smallest possible $5n_0-X$ |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 4 | 6 | 6 | | | 4 |
| 3 | 9 | 11 | 11 | 9 | | 4 |
| 4 | 12 | 15 | 16 | 16 | 12 | 4 |

This proves the claim. So 6 is a sum of $k\ge2$ numbers that are 2 or at least 4. Either all three summands are 2, or there are two summands with values 2 and 4. In the first case $q=3(1;1)$, which is false. In the second case $q-(1;1)=(4;2,1^{10},0^{d-11})=p$ is null, but $Q(p)=2$.

(c) Suppose $r=n_1+\dots+n_k$ with $n_i\in N_d$. Then $k\ge2$ and the time coordinates have sum 4, so each is at most 3. For $n\in N_d$ with $n_0\le3$ we have $B(r,n)\ge4n_0-\sum\lvert y_j\rvert\ge4n_0-n_0^2\ge3$. So $Q(r)=\sum_iB(r,n_i)\ge6$, a contradiction. ∎

**Lemma 17.** Let $d\ge11$. The number of integer vectors $u$ with $Q(u)=-1$ and $B(u,v)=0$ is $2(d-7)$ for $v=(3;1^7,0^{d-7})$ and $2(d-11)$ for $v=p$. The first count holds for all $d\ge7$.

*Proof.* Let $u=(u_0;y)$ with $\lvert y\rvert^2=u_0^2+1$. If $u_0=0$, then $y$ is $\pm$ a unit vector, and $B(u,v)=0$ holds exactly if this unit vector belongs to a coordinate where $v$ is 0. This gives the stated numbers. We show that $u_0\ne0$ is impossible. By changing the sign of $u$ we may take $u_0>0$.

First case: $3u_0=y_1+\dots+y_7$ gives $9u_0^2\le7(u_0^2+1)$, so $u_0=1$ and $\lvert y\rvert^2=2$. Then $y_1+\dots+y_7\le2\lt3$.

Second case: $4u_0=X$ with $X=2y_1+y_2+\dots+y_{11}$ gives $16u_0^2\le14(u_0^2+1)$, so $u_0\le2$. As in the proof of Proposition 16(a), $X\le2\lvert y_1\rvert+\lvert y\rvert^2-y_1^2\le\lvert y\rvert^2+1=u_0^2+2$. For $u_0=1,2$ this is $3\lt4$ and $6\lt8$. ∎

**Proof of Theorem 4(b).** The exceptions are Proposition 16. An element $h\in O_d^+$ with $hv=v'$ maps the vectors orthogonal to $v$ bijectively to those orthogonal to $v'$ and preserves norms. By Lemma 17 the vector $p$ is not in the orbit of $(3;1^7,0^{d-7})$. So there are two orbits of norm 2, one of norm 6, and for $d\ge12$ one of norm 4. ∎

## 12. Dimension 10

In this section $d=10$. For $k\le9$ let $c_k=B(g_k,g_{10})$. The values are

$$
(c_0,\dots,c_9)=(3,2,4,6,5,4,3,2,1,0),
$$

and $Q(g_{10})=-1$. For $v=\sum a_kg_k$ we have $3t-\sum x_i=B(v,g_{10})=\sum_{k\le9}c_ka_k-a_{10}$. So by Lemma 9 the integer points of $P_{10}$ correspond to

$$
\Lambda_{10}=\lbrace a\in\mathbb Z_{\ge0}^{11}:a_{10}\le c_0a_0+\dots+c_9a_9\rbrace .
$$

**Lemma 18.** Every nonzero integer point of $P_{10}$ is a sum of the 40 vectors $h_{i,j}=g_i+jg_{10}$ with $0\le i\le9$ and $0\le j\le c_i$. All of them lie in $F_{10}$.

*Proof.* The number of pairs is $\sum(c_i+1)=30+10$. Given $a\in\Lambda_{10}$, take $a_i$ copies of $g_i$ for each $i\le9$ and distribute the $a_{10}$ copies of $g_{10}$ over them, at most $c_i$ to each copy of $g_i$. There is room, because $a_{10}\le\sum c_ia_i$. The time coordinates are positive, and $Q(h_{i,j})=Q(g_i)+2jc_i-j^2\ge Q(g_i)\ge0$. ∎

**Lemma 19 (splitting).** Suppose that every even sum of one, two or three of the vectors $h_{i,j}$, except the vector $g_7$, lies in $M_{10}$. Then every nonzero even integer point of $P_{10}$ except $g_7$ lies in $M_{10}$.

*Proof.* For each $h_{i,j}$ the chamber coordinates $a_0,\dots,a_9$ have sum 1. For $g_7$ this sum is also 1. So a sum of vectors $h_{i,j}$ that equals $g_7$ consists of the single summand $h_{7,0}=g_7$.

Let $S$ be a nonempty list of vectors $h_{i,j}$, repetitions allowed, whose sum is even, and let $S$ be different from the list with the single entry $g_7$. We show by induction on the length of $S$ that its sum lies in $M_{10}$. For length at most 3 this is the hypothesis. Let the length be at least 4. Each even member of $S$ forms a block of its own, and the odd members, whose number is even, are grouped into blocks of two. If some block is not the single vector $g_7$, split it off. The rest has at least two members. If every block is the single vector $g_7$, split off two members. The rest again has at least two members. In both cases $S$ is divided into two shorter nonempty lists with even sums, and neither is the single vector $g_7$. By induction both sums lie in $M_{10}$. ∎

**The finite check.** There are 6271 lists of one, two or three vectors $h_{i,j}$ with even sum, up to order. They give 1389 different vectors, one of which is $g_7$. For each of the other 1388 the program finds a list of future null vectors in the original coordinates and checks that each of them is null, has positive time coordinate, and that their sum is the given vector. This is the hypothesis of Lemma 19. The proof needs only these positive certificates and not the completeness of any search.

**Proof of Theorem 3(a).** By Lemmas 7, 8, 18 and 19 every exception lies in the orbit of $g_7=(3;1^7,0^3)$, which is an exception by Proposition 11. ∎

## 13. Dimension 11

In this section $d=11$. Let $\gamma=g_{11}=(3;1^{11})$. Then $B(g_k,\gamma)=c_k$ for $k\le9$ with the same numbers $c_k$, $B(g_{10},\gamma)=-1$, $Q(\gamma)=-2$, $B(g_k,g_{10})=c_k$ for $k\le9$ and $Q(g_{10})=-1$. The integer points of $P_{11}$ correspond to

$$
\Lambda_{11}=\lbrace a\in\mathbb Z_{\ge0}^{12}:a_{10}+2a_{11}\le c_0a_0+\dots+c_9a_9\rbrace .
$$

**Lemma 20.** Every nonzero integer point of $P_{11}$ is a sum of vectors from the following list of 79:

- 69 *singles* $g_i+jg_{10}+kg_{11}$ with $0\le i\le9$ and $j,k\ge0$, $j+2k\le c_i$;
- 10 *pairs* $g_i+g_l+\frac{c_i+c_l}2g_{11}$ with $i\le l$ and $i,l\in\lbrace0,4,6,8\rbrace$, the indices with odd $c_i$.

All of them lie in $F_{11}$.

*Proof.* The number of singles is $\sum_i\sum_{k\le c_i/2}(c_i-2k+1)=6+4+9+16+12+9+6+4+2+1=69$.

Let $a\in\Lambda_{11}$ and $W=\sum_{i\le9}c_ia_i$. Take $a_i$ copies of $g_i$ for $i\le9$. We first attach the $a_{11}$ copies of $g_{11}$. A copy of $g_i$ with even $c_i$ can carry up to $c_i/2$ of them. Group the copies with odd $c_i$ into couples, with one copy left over if their number is odd. A couple $g_i,g_l$ can carry up to $\frac{c_i+c_l}2$, and the left-over copy up to $\frac{c_i-1}2$. The total capacity is $\lfloor W/2\rfloor\ge a_{11}$. Fill the copies with even $c_i$ first, then the couples one after the other, then the left-over copy. At most one couple is partly filled. It carries at most $\frac{c_i+c_l}2-1=\frac{c_i-1}2+\frac{c_l-1}2$, so its load can be divided between its two members with at most $\frac{c_i-1}2$ and $\frac{c_l-1}2$. Couples with load 0 are divided as well. The full couples are pairs of the list. All other copies are single, and a copy of $g_i$ with load $k$ has room for $c_i-2k\ge0$ copies of $g_{10}$. The full couples use up their share of $W$ exactly, so the total room is $W-2a_{11}\ge a_{10}$. Distribute the $a_{10}$ copies of $g_{10}$.

The time coordinates are positive. For a single put $m=j+k$. Then

$$
Q=Q(g_i)+2mc_i-j^2-2jk-2k^2\ge Q(g_i)\ge0,
$$

because $2mc_i\ge2(j+k)(j+2k)\ge j^2+2jk+2k^2$. For a pair put $k=\frac{c_i+c_l}2$. Then $Q=Q(g_i+g_l)+2k\cdot2k-2k^2\ge Q(g_i+g_l)\ge0$ by Lemma 5(b). ∎

Three points of $P_{11}$ are exceptions by Propositions 11 and 16: $g_7$, $p=(4;2,1^{10})=g_1+g_{11}$ and $q=(5;3,1^{10})=2g_1+g_{11}$.

**Lemma 21 (splitting).** Suppose that every even sum of one, two or three vectors of the list of Lemma 20, except the vectors $g_7,p,q$, lies in $M_{11}$. Then every nonzero even integer point of $P_{11}$ except $g_7,p,q$ lies in $M_{11}$.

*Proof.* The sum $a_0+\dots+a_9$ is 1 for a single and 2 for a pair. So $g_7$ and $p$, where this sum is 1, are sums of list vectors only as themselves: $p=g_1+g_{11}$ is a single, because $c_1=2$. For $q$ the sum is 2, and only $a_1$ is involved. Since $c_1$ is even, no pair contains $g_1$. So $q$ is a sum of two singles with $i=1$, and $a_{10}=0$, $a_{11}=1$ leave only $q=g_1+p$. Call the lists $\lbrace g_7\rbrace$, $\lbrace p\rbrace$ and $\lbrace g_1,p\rbrace$ *bad*. A list that is not bad has a sum different from $g_7$, $p$ and $q$. The vectors $g_7$, $p$ and $g_1$ are even.

Let $S$ be a nonempty list of vectors from Lemma 20 with even sum that is not bad. We show by induction on the length of $S$ that its sum lies in $M_{11}$. For length at most 3 this is the hypothesis. For length at least 4 we divide $S$ into two nonempty lists with even sums that are not bad. Form blocks as in the proof of Lemma 19: single even members and couples of odd members. A bad block is $\lbrace g_7\rbrace$ or $\lbrace p\rbrace$, since $\lbrace g_1,p\rbrace$ consists of two even members.

- *Length at least 5.* If some block is not bad, split it off. The rest has at least three members, so it is not bad. If all blocks are bad, then $S$ consists of copies of $g_7$ and $p$. Split off two equal members. They do not form a bad list, and the rest has at least three members.
- *Length 4.* If some even member is neither $g_7$ nor $p$, split it off. The rest has three members. Otherwise, if there is a couple of odd members, split it off. The rest has two members and does not contain $g_1$, so it is not bad. Otherwise $S$ consists of four copies of $g_7$ and $p$. Two of them are equal. Split these off. The rest has two members and does not contain $g_1$. ∎

**The finite check.** There are 46268 lists of one, two or three vectors of Lemma 20 with even sum, up to order. They give 9941 different vectors. The program finds and checks an explicit decomposition into future null vectors for each of the 9938 vectors different from $g_7$, $p$ and $q$. This is the hypothesis of Lemma 21.

**Proof of Theorem 3(b).** By Lemmas 7, 8, 20 and 21 every exception lies in the orbit of $g_7$, $p$ or $q$. These are exceptions by Propositions 11 and 16, and their orbits are different by Theorem 4(b). ∎

## 14. Remarks

**Remark 1 (why seven).** The vector $(3;1^d)$ has a geometric meaning. The Picard lattice of the projective plane blown up at $d$ points is $\mathbb Z^{1+d}$ with the form $B$, and $(3;1^d)$ is the anticanonical class $-K$. Lemma 5(c) for $c=-K$ is the familiar statement that $C\cdot C+K\cdot C$ is even. For $d\le8$ points in general position the surface is a del Pezzo surface of degree $(-K)^2=9-d$. The first exception $g_7$ is the anticanonical class of the del Pezzo surface of degree 2: every null class $n$ in the future cone satisfies $-K\cdot n\ge2$, and $(-K)\cdot(-K)=2$. For $d=8$ the second orbit is that of $-2K$ in degree 1. For $d=9$ the class $-K$ itself is null, and the exceptions $g_7+k(-K)$ run off to infinity along it.

**Remark 2 (residues modulo 2 do not decide).** The orbit of norm 4 in dimension 8 is described by congruences. For the orbit of norm 2 the residues modulo 2 do not suffice. If $Q(v)=2$ and $d=8$, then the number of odd space coordinates is 2 or 6 for even $t$ and 3 or 7 for odd $t$. In each of these four cases there are sums of light segments and exceptions:

| $t$ | odd space coordinates | in $M_8$ | exception |
| --- | --- | --- | --- |
| even | 2 | $(2;1^2)$ | $(6;3,2^6,1)$ |
| even | 6 | $(4;3,1^5)$ | $(4;2^2,1^6)$ |
| odd | 3 | $(3;2,1^3)$ | $(5;2^5,1^3)$ |
| odd | 7 | $(5;4,1^7)$ | $(3;1^7)$ |

**Remark 3 (exceptions of norm 2 and orthogonal complements).** Let $v\in F_d$ with $Q(v)=2$, and let $v^\perp$ be the lattice of integer vectors orthogonal to $v$. Then $v\in M_d$ if and only if $v^\perp$ is the orthogonal sum of $\mathbb Zw$ with $Q(w)=-2$ and a unimodular lattice $U$. Indeed, if $v=e+f$ with $e,f\in N_d$, then $B(e,f)=1$, so $\mathbb Ze+\mathbb Zf$ is unimodular and $\mathbb Z^{1+d}$ is the orthogonal sum of it and a unimodular lattice $U$. Then $v^\perp=\mathbb Z(e-f)\oplus U$. Conversely, the orthogonal complement of $U$ in $\mathbb Z^{1+d}$ is unimodular of rank 2 and contains $v$ and $w$. The sublattice $\mathbb Zv+\mathbb Zw$ has determinant $-4$, so its index is 2. One of $v/2$, $w/2$, $(v+w)/2$ is an integer vector. The first two would have norm $\pm\frac12$. So $e=(v+w)/2$ is an integer null vector with $B(v,e)=1$. It lies in $N_d$, since otherwise $-e\in N_d$ and $B(v,-e)=-1$ contradicts Lemma 5(a). Lemma 6(b) applies.

**Remark 4 (finiteness for a fixed norm).** For fixed $d$ and $m\ge1$ the vectors $v\in F_d$ with $Q(v)=m$ form finitely many $O_d^+$-orbits. This is standard. The index of $\mathbb Zv\oplus v^\perp$ in $\mathbb Z^{1+d}$ is a divisor of $m$, so the definite lattice $v^\perp$ has determinant at most $m$ in absolute value. There are finitely many such lattices up to isometry, and finitely many ways to extend $\mathbb Zv\oplus v^\perp$ to a unimodular lattice. An isometry that respects these data and maps $v$ to $v'$ belongs to $O_d^+$. So the number of orbits of exceptions in dimension $d$ is finite if and only if the norms of the exceptions are bounded. In dimension 9 they are $2,6,10,\dots$, in dimensions 7, 8, 10 and 11 the largest is 2, 4, 2 and 6.

**What this says about the book.** The sentence of Section 39.20.2 is correct, and it holds word for word with any number $d\le6$ of space dimensions in place of three. The argument of the book, descent by Coxeter's reflection and a splitting of the reduced vector, carries over with the seven identities of Table I and relation (R). It cannot be extended further: with seven or more space dimensions the displacement $(3;1^7,0^{d-7})$ with $\Delta\tau^2=2$ satisfies the parity condition and is not a path of light segments.

## 15. Literature and what is new

- The case $d=3$ is stated and proved in the book. The picture of a particle that zigzags along integral null lines is in A. Schild, *Discrete space-time and integral Lorentz transformations*, Canadian Journal of Mathematics 1 (1949), 29–47, p. 30, [doi:10.4153/CJM-1949-003-4](https://doi.org/10.4153/CJM-1949-003-4). The reflection $R_1$ for $d=3$ is due to H. S. M. Coxeter. The appendix to that paper, p. 47, describes it and uses the descent with it to prove that the primitive integral null vectors form one orbit. A newer account of the integral Lorentz group for $d=3$ is G. Jensen and C. Pommerenke, *Discrete space-time and Lorentz transformations*, Canadian Mathematical Bulletin 59 (2016), 123–135, [doi:10.4153/CMB-2015-066-4](https://doi.org/10.4153/CMB-2015-066-4).
- The descent of Lemma 8 is the standard reduction for the odd unimodular lattice of signature $(1,d)$. Its reflection group for general $d$ was studied by È. B. Vinberg, *On groups of unit elements of certain quadratic forms*, Mathematics of the USSR-Sbornik 16 (1972), 17–35, [doi:10.1070/SM1972v016n01ABEH001346](https://doi.org/10.1070/SM1972v016n01ABEH001346), and by È. B. Vinberg and I. M. Kaplinskaja, *The groups $O_{18,1}(\mathbb Z)$ and $O_{19,1}(\mathbb Z)$*, Doklady Akademii Nauk SSSR 238 (1978), 1273–1275. The proofs above use only that the descent stops, not that $C_d$, $P_{10}$ or $P_{11}$ is a fundamental domain.
- For small $d$ the primitive integer null vectors themselves are generated from finitely many starting vectors by finitely many integer matrices, see D. Cass and P. J. Arpaia, *Matrix generation of Pythagorean n-tuples*, Proceedings of the American Mathematical Society 109 (1990), 1–7, [doi:10.2307/2048355](https://doi.org/10.2307/2048355). That is a statement about single light segments. This note is about their sums.
- On a del Pezzo surface every nef class is a nonnegative integer combination of pullbacks of minimal ample classes along a chain of contractions, the last of which may be a conic bundle: D. Testa, A. Várilly-Alvarado and M. Velasco, *Cox rings of degree one del Pezzo surfaces*, Algebra & Number Theory 3 (2009), 729–761, Corollary 3.3, [doi:10.2140/ant.2009.3.729](https://doi.org/10.2140/ant.2009.3.729). For the plane blown up at $k\ge3$ points the minimal ample class is $-K=(3;1^k)$, which is the vector $g_k$. So the coordinates of Lemma 9 are a version of this decomposition.
- For $2\le d\le9$ the primitive characteristic vectors of norm $9-d$ form a single orbit of the isometry group of $\mathbb Z^{1+d}$: Y. Hamada and G. J. Loges, *A finite 6d supergravity landscape from anomalies*, preprint (2025), Appendix A, Theorem 1, [doi:10.48550/arXiv.2507.20949](https://doi.org/10.48550/arXiv.2507.20949). The proof there uses the same descent. So it is known that the characteristic vectors of norm 2 in $F_7$ form one orbit, and that the same holds for those of norm 1 in $F_8$ and for the primitive ones in $N_9$. That statement does not concern sums of null vectors.
- For the even unimodular lattice of signature $(1,9)$, which is the lattice of numerical classes of an Enriques surface, the corresponding question has a positive answer: every effective class $H$ with $H^2\ge0$ is a sum of effective isotropic classes. See A. L. Knutsen and A. F. Lopez, *Brill–Noether theory of curves on Enriques surfaces I: the positive cone and gonality*, Mathematische Zeitschrift 261 (2009), 659–690, Lemma 2.12, [doi:10.1007/s00209-008-0349-y](https://doi.org/10.1007/s00209-008-0349-y), and C. Ciliberto, T. Dedieu, C. Galati and A. L. Knutsen, *Irreducible unirational and uniruled components of moduli spaces of polarized Enriques surfaces*, Mathematische Zeitschrift 303 (2023), article 73, Lemma 4.3 and Corollary 4.6, [doi:10.1007/s00209-023-03226-5](https://doi.org/10.1007/s00209-023-03226-5). Theorem 2(c) shows that the odd lattice of the same signature behaves differently.

The methods are standard: reflection descent, parity of characteristic vectors and splitting identities. New relative to these sources are the threshold $d\le6$, the obstruction of Lemma 12, the descriptions of all exceptions in dimensions 7 to 11, and the families and lower bounds of Theorem 4. A short literature search found no source for these statements. The search was limited, and no claim of priority is made.

## 16. Finite checks

The program [sums-of-integer-null-vectors.py](sums-of-integer-null-vectors.py) uses only the Python standard library and exact integer arithmetic, reads no files and uses fixed random seeds. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/sums-of-integer-null-vectors.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `195 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time.

Only two groups of checks are part of a proof: the certificate checks of Sections 12 and 13. The splitting tables can be verified by hand. All other checks test the written proofs in finite ranges.

| Statement | Range checked |
| --- | --- |
| Section 5 | norms, parities and chamber coordinates of the $g_k$ for $3\le d\le11$; each reflection is an integral involutive isometry that keeps the future cone |
| Tables I, II, III, relation (R), $2g_8\in M_9$ | every row: all summands are future null vectors with the stated sum |
| Propositions 10, 13, 14, 15 | the case analysis of the proofs, run as an algorithm on 28993 even combinations with at most 7 to 9 summands, for $d=8,9$ also with up to 12 copies of $g_8$. It returns a valid decomposition everywhere except at the excluded points |
| Propositions 11 and 16 | complete lists of the null vectors with small $B(v,n)$ for $d\le14$; exhaustive search finds no decomposition of $g_7$ for $7\le d\le12$, of $q$ for $11\le d\le14$ and of $r$ for $12\le d\le14$ |
| Lemma 12 and Theorem 4(a) | the characteristic vectors of Section 7; the family $v_k$ for $k\le5$ and all $d\equiv1\bmod8$ with $9\le d\le105$; exhaustive search for $d=9$, $k\le4$ and for $d=17,25$, $k\le2$ |
| Lemma 17 | complete counts for $d=11,12,13$ |
| Lemmas 18 to 21 | the lists of 40 and 79 vectors and their membership in the chamber and the future cone; the greedy distributions on 2000 and 3000 sampled points; the representations of $g_7,p,q$; the splitting on 814 lists of 4 to 10 vectors |
| Theorem 3 | the two certificate checks with 1388 and 9938 explicit decompositions |
| Theorems 1, 2, 3 | all even future vectors up to signed permutations with bounded $t$, see the next table |
| Remark 2 | the eight vectors of the table |

The last test decides membership in $M_d$ with the recursion of Lemma 6(c) and uses no reflections. So it is independent of the descent. The answers are then compared with the theorems. In dimensions 8 and 9 the descriptions by characteristic vectors are compared as well, with a separate search for $c$.

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| largest $t$ | 40 | 30 | 20 | 18 | 18 | 20 | 18 | 15 | 14 | 13 | 13 |
| even vectors | 440 | 2075 | 2692 | 5384 | 12908 | 48379 | 49898 | 26334 | 24491 | 20136 | 25700 |
| exceptions | 0 | 0 | 0 | 0 | 0 | 0 | 67 | 212 | 453 | 399 | 669 |

The search for null vectors in this recursion skips branches that cannot succeed. It is compared with a naive enumeration in 120 sampled cases with $d\le4$.

For $d=12$ the program also lists the exceptions with $t\le11$. They descend to six points of the chamber: $(3;1^7)$ and $(4;2,1^{10})$ of norm 2, $(4;1^{12})$ and $(8;4,2^{11})$ of norm 4, $(5;3,1^{10})$ and $(8;3^2,2^{10})$ of norm 6. This is a computation in a finite range and not a classification.

The checks do not cover the statements for all $t$ and all $d$, which rest on the written proofs, nor Remarks 1, 3 and 4.
