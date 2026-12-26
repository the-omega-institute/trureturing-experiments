# How fast can bounded angles approach the quantum value of the chained inequality?

Six measured angles of $30^\circ$ give the chained Bell inequality with three settings per side its best quantum value. The half-angle tangent $2-\sqrt3$ of $30^\circ$ is irrational. If every measured angle must have a rational half-angle tangent $t/s$ with $s,t\le M$, a gap $G_3(M)>0$ to the quantum value remains. The note [Bell scores when every angle has bounded height](height-capped-bell-angles.md) shows that this gap lies between constant multiples of $M^{-26/7}$ and $M^{-11/5}$. A count of the available choices suggests the exponent $\frac{24}7$. This note proves one half of that: $G_3(M)\ge0.0419\thinspace M^{-24/7}$ for every $M\ge1$. It also lowers the upper bound to $M^{-18/7}$ up to logarithms. Whether $\frac{24}7$ is the true exponent stays open.

## 0. Results

Rays, the cap $M$, $\Delta_N(M)$ and $G_n(M)$ are defined in Section 1. The question comes from [Section 39.12](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch39-s42-rfog-axioms-foveal-connection-and-rational-bell-tsirelson.md) of *Geometric Intuition for Quantum Computing*. Constants $c,C>0$ depend only on $\tau$ and $N$ unless they are given as numbers.

| Statement | Before | Now |
| :--- | :--- | :--- |
| Lower bound for $G_3(M)$ | $c\thinspace M^{-26/7}$ | $0.0419\thinspace M^{-24/7}$ for all $M\ge1$ (Theorem 2) |
| Upper bound for $G_3(M)$ | $C\thinspace M^{-11/5}$ | $C\thinspace M^{-18/7}(\log M)^3$ for $M\ge2$ (Theorem 3; $C$ is not computed) |
| $\Delta_N(M)$ for every quadratic $\tau=\tan\frac{\theta_0}2$ with $(\tau'-\tau)(1+\tau\tau')>0$ and every $N\ge2$ | $\ge c\thinspace M^{-4+2/(N+1)}$ | $\ge c\thinspace M^{-4N/(N+1)}$ (Theorem 1) |
| $\Delta_2(M)$ in the same case | no upper bound | between $c\thinspace M^{-2}$ and $C\thinspace M^{-2}$ (Theorem 1) |
| Even $N\ge4$ at $\theta_0=\frac\pi6$ | $\le C\thinspace M^{-11/5}$ | $\le C\thinspace M^{-2-(N-2)/(N+1)}(\log M)^{N/2}$ (Remark 5.1) |

The condition $(\tau'-\tau)(1+\tau\tau')>0$ is called the *positive branch* below. It is case (b) of Theorem 4 of the earlier note.

The new point is in Theorem 1. The earlier lower bound estimated $\sum_i\rho_i$ through the product of the $N$ norm forms. Here the norm of the numerator $A=\sum_i\alpha_i\prod_{j\ne i}\alpha_j'$ is estimated directly. Its Galois conjugate contains $N-1$ small factors in every term, so $|A'|$ is small and $|A|\ge1/|A'|$ is large. This gives exactly the exponent of the count. For $N=2$ the numerator is a rational number, and the exponent is $2$ instead of $\frac83$ (Section 7).

No cap with a gap much smaller than $M^{-24/7}$ can exist, by Theorem 1. At all 42 caps with $20\le M\le16000$ that were computed, the exact minima give $9.5\le G_3(M)\thinspace M^{24/7}\le45.4$ (Section 8).

## 1. Setting

A *ray* is $z=(s,t)\in\mathbb Z_{\ge0}^2$ with $\gcd(s,t)=1$. Its height is $H(z)=\max(s,t)$ and its angle is $\theta(z)=2\arctan(t/s)\in[0,\pi]$, with $\theta(0,1)=\pi$. Let $\mathcal A_M=\lbrace\theta(z):H(z)\le M\rbrace$.

Fix $\theta_0\in(0,\frac\pi4]$ and $N\ge2$. A multiset of $N$ rays $z_1,\dots,z_N$ is *admissible* if $\sum_i\theta_i\ge N\theta_0$. Put $u_i=\theta_i-\theta_0\in[-\theta_0,\pi-\theta_0]$, so admissibility means $\sum_iu_i\ge0$. The *deficit* is $V=\sum_i(\cos\theta_0-\cos\theta_i)$, and

$$
\Delta_N(M)=\min\lbrace V:\ z_1,\dots,z_N\text{ admissible},\ H(z_i)\le M\rbrace .
$$

The minimum is over a finite nonempty set: $N$ copies of $(1,1)$ have $\theta=\frac\pi2\ge\theta_0$. Put $G_n(M)=\frac12\Delta_{2n}(M)$ with $\theta_0=\frac\pi{2n}$, so that $N\theta_0=\pi$. Since $\mathcal A_M\subseteq\mathcal A_{M+1}$, $\Delta_N$ and $G_n$ are nonincreasing in $M$.

**Exact angle test.** Write $w_i=s_i+\mathrm it_i$. Then $\theta_i=2\arg w_i$ with $\arg w_i\in[0,\frac\pi2]$, and admissibility is $\sum_i\arg w_i\ge N\theta_0/2$. Multiplying $w_1,w_2,\dots$ one at a time, the running argument advances by at most $\frac\pi2$ per step. The quadrant of each partial product is read off from the signs of its integer coordinates, so $\lfloor\sum_i\arg w_i/(\pi/2)\rfloor$ is computed exactly. For $N\theta_0=\pi$ admissibility is exactly "this count is at least $1$". When $\sum_i\arg w_i<\frac{3\pi}2$ it is equivalent to $\operatorname{Re}\prod_iw_i\le0$. The program of §8 uses this test.

**Proposition 0 (link with $I_n$).** The book writes $I_n=1-\frac12[(1-\cos\theta_L)-\sum_{i<N}(1-\cos\theta_i)]$ for the $2n-1$ chain angles $\theta_i$ and the closing angle $\theta_L$, with $N=2n$. Put $\theta_N=\pi-\theta_L$. This is again in $\mathcal A_M$ with the same height, because $[s:t]\mapsto[t:s]$ sends $\theta$ to $\pi-\theta$. Then

$$
I_n=n-\tfrac12\sum_{i=1}^N\cos\theta_i,\qquad I_n-n\bigl(1-\cos\tfrac\pi{2n}\bigr)=\tfrac12V .
$$

(a) The triangle inequality for angles between unit vectors, applied along the chain, gives $\theta_L\le\sum_{i<N}\theta_i$, that is, admissibility. Hence every configuration of unit vectors in any dimension whose $2n$ measured angles all lie in $\mathcal A_M$ has $I_n\ge n(1-\cos\frac\pi{2n})+G_n(M)$.

(b) Conversely, sort the angles of an admissible tuple increasingly. Suppose that $\Phi:=\sum_{i\le N-2}\theta_i$ satisfies $\Phi+\theta_{N-1}\le\pi$ and $\lvert\Phi-\theta_{N-1}\rvert\le\pi-\theta_N$. Then the tuple is realised in $\mathbb R^3$: there are unit vectors $v_0,\dots,v_{N-1}$ with $\angle(v_{i-1},v_i)=\theta_i$ for $i<N$ and $\angle(v_0,v_{N-1})=\pi-\theta_N$. Place $v_0,\dots,v_{N-2}$ in a plane with all turns in the same sense, so that $\angle(v_0,v_{N-2})=\Phi\le\pi$. Put $v_{N-1}=\cos\theta_{N-1}\thinspace v_{N-2}+\sin\theta_{N-1}(\cos\psi\thinspace n+\sin\psi\thinspace e)$, where $n$ is the unit normal to $v_{N-2}$ in the plane pointing forward and $e$ is normal to the plane. Then $\cos\angle(v_0,v_{N-1})=\cos\theta_{N-1}\cos\Phi-\sin\theta_{N-1}\sin\Phi\cos\psi$. As $\psi$ runs over $[0,\pi]$, the angle $\angle(v_0,v_{N-1})$ runs continuously over $[|\Phi-\theta_{N-1}|,\Phi+\theta_{N-1}]$. This interval contains $\pi-\theta_N$: the upper end because the tuple is admissible ($\Phi+\theta_{N-1}\ge\pi-\theta_N$), the lower end by the second hypothesis.

When $V<0.00424$ at $n=3$, Lemma 4(2) gives $|u_i|\le0.1$ for all $i$, so every $\theta_i\in[0.4236,0.6236]$. Then $\Phi+\theta_5\le5\cdot0.6236<\pi$, $\Phi-\theta_5\le4\cdot0.6236-0.4236<2.08$, $\theta_5-\Phi<0$, and $\pi-\theta_6\ge\pi-0.6236>2.51$. By §8, $V=2G_3(20)<8.3\cdot10^{-4}$, and $G_3$ is nonincreasing, so this covers every $M\ge20$. For $M<20$ the program checks the three inequalities on the computed optimum. Hence **$\min I_3=3-\frac32\sqrt3+G_3(M)$ over unit vectors in $\mathbb R^3$, for every $M$**, and all statements about $G_3$ below are statements about the least height-capped $I_3$.

## 2. The deficit and the algebraic coordinates

**Lemma 1 (deficit).** Let $g(u)=\cos\theta_0(1-\cos u)-\sin\theta_0(u-\sin u)$. Then:

1. $\cos\theta_0-\cos(\theta_0+u)=\sin\theta_0\thinspace u+g(u)$.
2. $g'(u)=2\sin\frac u2\cos(\theta_0+\frac u2)$. So $g$ decreases on $[-\theta_0,0]$, increases on $[0,\pi-2\theta_0]$ and decreases on $[\pi-2\theta_0,\pi-\theta_0]$.
3. $g(\pi-\theta_0)>0$.
4. There is $\kappa=\kappa(\theta_0)>0$ with $g(u)\ge\kappa u^2$ on $[-\theta_0,\pi-\theta_0]$.

Consequently, for an admissible tuple $V=\sin\theta_0\sum_iu_i+\sum_ig(u_i)$ with both parts $\ge0$. Hence $\sum_iu_i\le V/\sin\theta_0$, $g(u_i)\le V$ for every $i$, and $\sum_iu_i^2\le V/\kappa$.

*Proof.* (1): $\cos\theta_0-\cos\theta_0\cos u+\sin\theta_0\sin u=\cos\theta_0(1-\cos u)+\sin\theta_0u-\sin\theta_0(u-\sin u)$. (2): $g'=\cos\theta_0\sin u-\sin\theta_0(1-\cos u)=2\sin\frac u2(\cos\theta_0\cos\frac u2-\sin\theta_0\sin\frac u2)$. On the domain $\theta_0+\frac u2\in[\frac{\theta_0}2,\frac{\pi+\theta_0}2]$, so the cosine factor is positive exactly for $u<\pi-2\theta_0$, and the sine factor has the sign of $u$. This gives the stated pattern. (3): $h(\theta_0):=g(\pi-\theta_0)=1+\cos\theta_0-(\pi-\theta_0)\sin\theta_0$ has $h'=-(\pi-\theta_0)\cos\theta_0<0$, and $h(\frac\pi4)=1+\frac1{\sqrt2}-\frac{3\pi}{4\sqrt2}>0.04$. (4): By (2) and (3), $g>0$ on $[-\theta_0,\pi-\theta_0]\setminus\lbrace0\rbrace$. Also $g(u)/u^2\to\frac12\cos\theta_0>0$ as $u\to0$. So $g(u)/u^2$ extends to a positive continuous function on the compact interval, and $\kappa$ is its minimum. ∎

**Coordinates.** Let $\tau=\tan\frac{\theta_0}2\in(0,1)$ be a quadratic irrational, with conjugate $\tau'$ and field $K=\mathbb Q(\tau)$. Put $D=\tau'-\tau\ne0$, and let $Q_0\ge1$ be an integer with $Q_0\tau$ an algebraic integer. For a ray $z=(s,t)$ put

$$
\alpha=t-s\tau,\qquad\alpha'=t-s\tau',\qquad\rho=\alpha/\alpha' .
$$

Since $s,t\in\mathbb Z$, $\alpha'$ is the Galois conjugate of $\alpha$. Both are nonzero because $\tau,\tau'\notin\mathbb Q$. Also $Q_0\alpha\in\mathcal O_K$.

**Lemma 2.**

(a) $\tan\frac u2=\dfrac{a\rho}{1-b\rho}$ with $a=\dfrac{-D}{1+\tau^2}$ and $b=\dfrac{1+\tau\tau'}{1+\tau^2}$, and $1-b\rho\ne0$.

(b) $|\alpha'|\le(1+|\tau'|)H(z)$.

(c) $\operatorname{sign}(ab)=-\operatorname{sign}\bigl((\tau'-\tau)(1+\tau\tau')\bigr)$. So the positive branch is $ab<0$.

(d) There are $r_0\in(0,1)$ and $C_1,c_1,c_0>0$, depending on $\tau$, with the following properties. If $|\rho|\le r_0$, then $|u-2a\rho-2ab\rho^2|\le C_1|\rho|^3$, $C_1r_0\le\frac12|ab|$ and $|u|\ge c_1|\rho|$. If $|\rho|>r_0$, then $|u|\ge c_0$.

*Proof.* (a) $\tan\frac u2=\tan(\arctan\frac ts-\arctan\tau)=\frac{t-s\tau}{s+t\tau}$, with denominator $s+t\tau>0$. From $\alpha-\alpha'=sD$ and $\tau'\alpha-\tau\alpha'=tD$,

$$
s+t\tau=\frac{(1+\tau\tau')\alpha-(1+\tau^2)\alpha'}D=-\frac{(1+\tau^2)\alpha'}D\thinspace (1-b\rho),
$$

and dividing $\alpha=t-s\tau$ by this gives the formula. Also $1-b\rho\ne0$ because $s+t\tau\ne0$.

(b) $|t-s\tau'|\le t+|\tau'|s$.

(c) $ab=-D(1+\tau\tau')/(1+\tau^2)^2$.

(d) The function $\varphi(\rho)=2\arctan\frac{a\rho}{1-b\rho}$ is real-analytic on $|\rho|<1/|b|$. It has $\varphi(\rho)=2a\rho+2ab\rho^2+O(\rho^3)$, because $\frac{a\rho}{1-b\rho}=a\rho+ab\rho^2+O(\rho^3)$ and $2\arctan y=2y+O(y^3)$. Both $u/2$ and $\varphi/2$ lie in $(-\frac\pi2,\frac\pi2)$, since $u\in[-\theta_0,\pi-\theta_0]$. So (a) gives $u=\varphi(\rho)$ for $|\rho|<1/|b|$. Taylor's theorem on $|\rho|\le\frac1{2|b|}$ gives $C_1$. Since $\varphi(\rho)/\rho\to2a\ne0$, a small $r_0$ gives $|u|\ge|a||\rho|$. Shrinking $r_0$ gives $C_1r_0\le\frac12|ab|$. If $|\rho|>r_0$, then $|\tan\frac u2|=|a|/|\rho^{-1}-b|\ge|a|/(r_0^{-1}+|b|)$, which bounds $|u|$ below. ∎

**Lemma 3 (sign in the positive branch).** Let $ab<0$. Take an admissible tuple whose rays all have $|\rho_i|\le r_0$. Then

$$
a\sum_i\rho_i\ \ge\ \tfrac34|ab|\sum_i\rho_i^2>0,\qquad 2|a|\thinspace\Bigl|\sum_i\rho_i\Bigr|\le\sum_iu_i+\tfrac52|ab|\sum_i\rho_i^2 .
$$

*Proof.* Write $u_i=2a\rho_i+2ab\rho_i^2+E_i$ with $|E_i|\le C_1|\rho_i|^3\le\frac12|ab|\rho_i^2$. From $\sum_iu_i\ge0$ and $2ab=-2|ab|$ we get $2a\sum\rho_i\ge2|ab|\sum\rho_i^2-\frac12|ab|\sum\rho_i^2$. For the second inequality, $2a\sum\rho_i=\sum u_i+2|ab|\sum\rho_i^2-\sum E_i$. The value is positive because $\rho_i\ne0$. ∎

## 3. Theorem 1: the sharp lower exponent

**Theorem 1.** Let $\theta_0\in(0,\frac\pi4]$ and let $\tau=\tan\frac{\theta_0}2$ be a quadratic irrational with $(\tau'-\tau)(1+\tau\tau')>0$. For every $N\ge2$ there is $c>0$ with

$$
\Delta_N(M)\ \ge\ c\thinspace M^{-4N/(N+1)}\qquad(M\ge1).
$$

For $N=2$ moreover $c\thinspace M^{-2}\le\Delta_2(M)\le C\thinspace M^{-2}$.

*Proof.* Take an admissible tuple of height $\le M$ with deficit $V$.

*Case 1: some $|\rho_i|>r_0$.* Then $|u_i|\ge c_0$, and Lemma 1 gives $V\ge g(u_i)\ge\kappa c_0^2$.

*Case 2: all $|\rho_i|\le r_0$.* Put $R=\max_i|\rho_i|$. By Lemma 2(d) and Lemma 1, $R\le\max_i|u_i|/c_1\le c_1^{-1}\sqrt{V/\kappa}$. By Lemma 3, $\sum\rho_i\ne0$, and

$$
\Bigl|\sum_i\rho_i\Bigr|\le\frac{V/\sin\theta_0+\frac52|ab|\thinspace c_1^{-2}V/\kappa}{2|a|}=:C_2V . \tag{3.1}
$$

Now the algebra. Put

$$
B=\prod_{j=1}^N\alpha_j',\qquad A=\sum_{i=1}^N\alpha_i\prod_{j\ne i}\alpha_j',\qquad\text{so}\qquad\sum_i\rho_i=\frac AB .
$$

The Galois conjugation $\sigma$ of $K$ swaps each $\alpha_j$ with $\alpha_j'$. So $A'=\sigma(A)=\sum_i\alpha_i'\prod_{j\ne i}\alpha_j$. Here $Q_0^NA\in\mathcal O_K$, and $A\ne0$ because $\sum\rho_i\ne0$. Hence $Q_0^{2N}|A|\thinspace |A'|=|\mathcal N(Q_0^NA)|\ge1$. By Lemma 2(b), $|\alpha_j'|\le(1+|\tau'|)M$ and $|\alpha_j|=|\rho_j||\alpha_j'|\le R(1+|\tau'|)M$. Every term of $A'$ has one factor of the first kind and $N-1$ of the second, so

$$
|A'|\le N(1+|\tau'|)^NM^NR^{N-1},\qquad|B|\le(1+|\tau'|)^NM^N,
$$

$$
\Bigl|\sum_i\rho_i\Bigr|=\frac{|A|}{|B|}\ge\frac1{Q_0^{2N}|A'|\thinspace |B|}\ge\frac{1}{Q_0^{2N}N(1+|\tau'|)^{2N}}\thinspace M^{-2N}R^{-(N-1)} . \tag{3.2}
$$

Insert $R\le C\sqrt V$ into (3.2) and compare with (3.1). This gives $V\cdot V^{(N-1)/2}\ge cM^{-2N}$, that is $V\ge c_4M^{-4N/(N+1)}$.

Both cases together give $V\ge\min(\kappa c_0^2,\thinspace c_4M^{-4N/(N+1)})\ge\min(\kappa c_0^2,c_4)\thinspace M^{-4N/(N+1)}$.

*$N=2$, lower bound.* Here $A=\alpha_1\alpha_2'+\alpha_2\alpha_1'=A'$ is rational, and $Q_0^2A\in\mathcal O_K\cap\mathbb Q=\mathbb Z\setminus\lbrace0\rbrace$. So $|\sum\rho_i|\ge Q_0^{-2}/((1+|\tau'|)^2M^2)$, and (3.1) gives $V\ge cM^{-2}$ in Case 2.

*$N=2$, upper bound (in fact for every $N$).* The continued fraction of the quadratic irrational $\tau=[0;a_1,a_2,\dots]$ is eventually periodic (Lagrange), so $a_j\le\bar a$ for all $j$. The convergents $p_k/q_k$ with odd $k$ exceed $\tau$, and $0<p_k/q_k-\tau<q_k^{-2}$. The ray $(q_k,p_k)$ is coprime and has height $q_k$, since $p_k\le q_k$. Its $u=2(\arctan\frac{p_k}{q_k}-\arctan\tau)$ lies in $(0,2q_k^{-2})$.

Take the largest odd $k$ with $q_k\le M$. Then $M<q_{k+2}\le(\bar a+1)^2q_k$, so $u<2(\bar a+1)^4M^{-2}$. The tuple of $N$ copies of this ray is admissible, and its deficit is $N(\cos\theta_0-\cos(\theta_0+u))\le N u$. For $M<q_1$ use $N$ copies of $(1,1)$, with deficit $\le N\le Nq_1^2M^{-2}$. ∎

**Remark 3.1.** The earlier note proved $\Delta_N\ge cM^{-4+2/(N+1)}$ through $|\sum\rho_i|\ge c/(Q^2M^2)$, where $Q$ is the product of the $N$ norm forms. Since $M^{-4N/(N+1)}=M^{-4+4/(N+1)}$, Theorem 1 improves the exponent by $2/(N+1)$ for every $N$. For the chained inequality with $n=3$ ($N=6$) this is $26/7\to24/7$. In the other branch $ab>0$ Lemma 3 fails: a tuple with $\sum\rho_i=0$, for instance a ray and its companion $\rho(z^*)=-\rho(z)$, has $\sum u_i\approx2ab\sum\rho_i^2>0$ and is admissible with $A=0$. Theorem 1 says nothing about that branch.

## 4. Theorem 2: explicit constants for $\theta_0=\pi/6$

Here $\tau=2-\sqrt3$, $\tau'=2+\sqrt3$, $\tau\tau'=1$, $1+\tau^2=4\tau$, $D=2\sqrt3$, $\mathbb Z[\tau]=\mathbb Z[\sqrt3]=\mathcal O_K$ and $Q_0=1$. Lemma 2 gives

$$
a=-\frac{3+2\sqrt3}2=-3.23205\ldots,\qquad b=\frac{2+\sqrt3}2=1.86603\ldots,\qquad ab=-6.03109\ldots
$$

For $\alpha=x+y\sqrt3$ one has $(s,t)=(y,\thinspace x+2y)$.

**Lemma 4.** For $\theta_0=\frac\pi6$:

1. $g(u)\ge\kappa u^2$ with $\kappa=0.4243$ for $|u|\le0.1$.
2. $g(u)\ge0.00424$ for $u\in[-\frac\pi6,\frac{5\pi}6]$ with $|u|\ge0.1$.
3. If $|u|\le0.1$, then $|\rho|\le0.015947$ and $|\rho|\le0.159437\thinspace |u|$.
4. If $|\rho|\le0.015947$, then $u=2a\rho+2ab\rho^2+E$ with $|E|\le48|\rho|^3$, $|u|\le6.664|\rho|$, and $g(u)\le\frac12u^2$ when also $|u|\le0.1$.
5. If $|u|\le0.1$, then $t<s$, so $H(z)=s$, and $|\alpha'|\le3.5171\thinspace s$.

*Proof.*

(1) For $|u|\le0.1$ we have $1-\cos u\ge\frac{u^2}2-\frac{u^4}{24}$ and $|u-\sin u|\le\frac{|u|^3}6$. So $g(u)\ge u^2\bigl(\frac{\sqrt3}4-\frac{\sqrt3}{48}\cdot0.01-\frac{0.1}{12}\bigr)>0.42431\thinspace u^2$.

(2) By Lemma 1(2) the minimum of $g$ over $|u|\ge0.1$ is $\min(g(-0.1),g(0.1),g(\frac{5\pi}6))$. By (1) the first two are $\ge0.004243$, and $g(\frac{5\pi}6)=1+\frac{\sqrt3}2-\frac{5\pi}{12}>0.557$.

(3) Put $x=\tan\frac u2$. Then $|x|\le\tan0.05<0.05005$ and $\rho=x/(a+bx)$ with $|a+bx|\ge|a|-0.05005\thinspace b>3.13865$. So $|\rho|<0.05005/3.13865<0.015947$. Also $|x|\le\frac{\tan0.05}{0.05}\frac{|u|}2$, since $\tan y/y$ increases, which gives $|\rho|\le\frac{1.000835}{2\cdot3.13865}|u|<0.159437|u|$.

(4) Put $y=\frac{a\rho}{1-b\rho}=a\rho+ab\rho^2+\frac{ab^2\rho^3}{1-b\rho}$, with $1-b|\rho|>0.970144$. Then $u=2\arctan y$ by Lemma 2(d), and $|\arctan y-y|\le|y|^3/3$ for real $y$, since $\arctan y-y=-\int_0^y\frac{v^2}{1+v^2}dv$. With $|y|\le\frac{|a|}{0.970144}|\rho|\le3.33152|\rho|$ (note $|a|/0.970144=3.33151\ldots$) we get $|E|\le\bigl(\frac{2|a|b^2}{0.970144}+\frac23\cdot3.33152^3\bigr)|\rho|^3<(23.202+24.652)|\rho|^3$. Also $|u|=2|\arctan y|\le2|y|\le6.664|\rho|$. Finally $g(u)\le\frac{\sqrt3}2\frac{u^2}2+\frac12\frac{|u|^3}6\le u^2(0.4331+0.0084)$.

(5) $\theta\in[\frac\pi6-0.1,\frac\pi6+0.1]$ gives $t/s=\tan\frac\theta2\in[0.21502,0.32232]$, and $|\alpha'|=s\tau'-t\le(3.73206-0.21502)s$. ∎

**Theorem 2.** Let $\theta_0=\frac\pi6$, $N\ge2$, and put $\lambda=3.5171$, $\varrho=0.244767$,

$$
K_N=\Bigl(\frac{|a|}{N\lambda^{2N}\varrho^{N-1}}\Bigr)^{2/(N+1)},\qquad K_2'=\frac{2|a|}{\lambda^2}>0.5225 .
$$

Then every admissible $N$-tuple of height $\le M$ has

$$
V\ \ge\ \min\bigl(0.00424,\ K_NM^{-4N/(N+1)}\bigr),\qquad\text{and for }N=2\text{ also }V\ge\min(0.00424,\ 0.5225\thinspace M^{-2}).
$$

Numerically $K_3>0.0974$ and $K_6>0.0839$. Hence:

- $G_3(M)\ge0.0419\thinspace M^{-24/7}$ for every $M\ge1$. For $M=1,2$ the exact values are $G_3(1)=\frac{3\sqrt3-4}2$ and $G_3(2)=\frac{3\sqrt3-22/5}2$.
- $\Delta_2(M)\ge0.5225\thinspace M^{-2}$ for $M\ge12$. Exact computation gives $\Delta_2(M)M^2\ge0.5868$ for $1\le M\le60$, so the bound holds for all $M\ge1$.
- $\Delta_3(M)\ge0.0974\thinspace M^{-3}$ for $M\ge3$. Exact computation covers $M=1,2$, so the bound holds for all $M\ge1$.
- $\Delta_2(M)\le17\thinspace M^{-2}$ for all $M\ge1$.

*Proof.* If some $|u_i|>0.1$, then $V\ge g(u_i)\ge0.00424$ by Lemmas 1 and 4(2). Otherwise all $|u_i|\le0.1$, so all $|\rho_i|\le0.015947$ and $H=s$.

*Sign.* By Lemma 4(4), $\sum u=2a\sum\rho+2ab\sum\rho^2+\sum E$ with $\sum|E|\le48\cdot0.015947\sum\rho^2\le0.7655\sum\rho^2$. Admissibility gives $2a\sum\rho\ge(12.0621-0.7655)\sum\rho^2>0$.

*Upper estimate of $|\sum\rho|$.* We have $2|a||\sum\rho|\le\sum u+12.828\sum\rho^2\le\sum u+12.828\cdot0.159437^2\sum u^2\le\sum u+0.32634\sum u^2$. Also $2V\ge\sum u+2\kappa\sum u^2$ with $2\kappa=0.8486>0.32634$. Hence $|\sum\rho|\le V/|a|$.

*Size of $\rho$.* $R=\max|\rho_i|\le0.159437\max|u_i|\le0.159437\sqrt{V/\kappa}\le\varrho\sqrt V$.

*Algebra.* As in (3.2), with $Q_0=1$, $|\alpha'|\le\lambda M$ and $|\alpha|\le R\lambda M$: $|\sum\rho|\ge1/(N\lambda^{2N}M^{2N}R^{N-1})$. Combining, $V/|a|\ge1/(N\lambda^{2N}\varrho^{N-1}M^{2N}V^{(N-1)/2})$, that is $V\ge K_NM^{-4N/(N+1)}$.

*$N=2$.* $A=\operatorname{Tr}(\alpha_1\alpha_2')=2(x_1x_2-3y_1y_2)$ for $\alpha_j=x_j+y_j\sqrt3$. This is an even integer, nonzero by the sign step, so $|\sum\rho|\ge2/(\lambda^2M^2)$ and $V\ge|a||\sum\rho|\ge K_2'M^{-2}$.

*Consequences.* $K_6\thinspace 3^{-24/7}<0.00195<0.00424$, and $M^{-24/7}$ decreases, so for $M\ge3$ the minimum is the second term. This gives $G_3=\frac12\Delta_6\ge0.0419M^{-24/7}$. For $M=1,2$ the exact minima are the values stated, $0.598\ldots$ and $0.398\ldots$, both larger than $0.0419$. The thresholds $0.5225/12^2<0.00424$ and $0.0974/3^3<0.00424$ give the next two items.

*Upper bound for $\Delta_2$.* Put $\alpha_k=\varepsilon^{-k}(1+\sqrt3)$ for $k\ge2$, with $\varepsilon=2+\sqrt3$. Then $\alpha_k'=\varepsilon^k(1-\sqrt3)<0$, $\alpha_k$ is primitive, and the corresponding rays are $(s_k,t_k)=(3,1),(11,3),(41,11),(153,41),\dots$ with

$$
s_k=\frac{\alpha_k-\alpha_k'}{2\sqrt3}=\frac{\varepsilon^k(\sqrt3-1)+\varepsilon^{-k}(\sqrt3+1)}{2\sqrt3},\qquad\rho_k=\frac{\alpha_k}{\alpha_k'}=-\varepsilon^{1-2k}.
$$

Since $a<0$ and $\rho_k<0$, $a\rho_k=|a|\varepsilon^{1-2k}>0$ and $1-b\rho_k>1$. So Lemma 2(a) gives $0<u_k<2a\rho_k=2|a|\varepsilon^{1-2k}$. Two copies of the ray $(s_k,t_k)$ form an admissible pair with deficit $V_k=2(\cos\theta_0-\cos(\theta_0+u_k))=u_k+2g(u_k)$. For $s_k\le M<s_{k+1}$ this gives $\Delta_2(M)M^2<V_ks_{k+1}^2$.

- $k=2$, $M\in[3,10]$: $V_2=\sqrt3-\frac85=0.13205\ldots$, and $V_2\cdot10^2<13.3$.
- $k\ge3$: $u_k\le2|a|\varepsilon^{-5}<0.0090$, so Lemma 4(4) gives $2g(u_k)\le u_k^2$ and $V_k\le1.009\thinspace u_k$. Then
$$
V_ks_{k+1}^2\le1.009\cdot\frac{|a|\varepsilon^3}6\Bigl((\sqrt3-1)+\varepsilon^{-2k-2}(\sqrt3+1)\Bigr)^2\le1.009\cdot15.01\cdot(1+10^{-4})^2<15.2 .
$$
- $M=1,2$: the exact minima are $\sqrt3-1$ and $\sqrt3-\frac65$, and $\Delta_2(2)\cdot4<2.13$.

So $\Delta_2(M)\le17M^{-2}$ for every $M\ge1$; asymptotically the constant is $\frac{|a|\varepsilon^3}6(\sqrt3-1)^2=15.006\ldots$ The program replays $V_k(s_{k+1}-1)^2\le17$ exactly for $2\le k\le40$. ∎

The constant $0.5225$ for $N=2$ is close to the truth: exact minima give $\Delta_2M^2\in[0.5868,1.72]$ for $12\le M\le60$ and $M=100,200,400,800$ (§8). The lower end is attained at $M=49$.

## 5. Theorem 3: an upper bound $M^{-18/7}(\log M)^3$ for $n=3$

From here on $\theta_0=\frac\pi6$, $\varepsilon=2+\sqrt3$ (a unit of norm $1$), and $r(\beta)=\beta/\beta'$ for $\beta\in\mathbb Z[\sqrt3]$.

**The family.** For $X\ge8$ let $\mathcal F_X$ contain one element $\beta$ for each prime $p\equiv1\pmod{12}$ with $X/2<p\le X$, chosen as follows.

- Since $p\equiv1\pmod4$, quadratic reciprocity gives $(\frac3p)=(\frac p3)=1$. So $p$ splits in $\mathbb Q(\sqrt3)$ as $\mathfrak p\mathfrak p'$ with $\mathfrak p\ne\mathfrak p'$.
- The class number of $\mathbb Q(\sqrt3)$ is $1$ and $\mathcal O_K=\mathbb Z[\sqrt3]$, so $\mathfrak p=(\beta)$ and $\mathcal N(\beta)=x^2-3y^2=\pm p$.
- The sign is $+$, because $x^2-3y^2\equiv x^2\pmod 3$ and $-p\equiv2\pmod 3$ is not a square.
- Replace $\beta$ by $-\beta$ if needed, so that $\beta>0$; then $\beta'=p/\beta>0$.
- Then multiply $\beta$ by the unique power of $\varepsilon$ that puts $r(\beta)$ into $[X,\varepsilon^2X)$. This is possible because $r(\varepsilon^j\beta)=\varepsilon^{2j}r(\beta)$.

Every $\beta\in\mathcal F_X$ is primitive in $\mathbb Z[\sqrt3]$, since $m\mid\beta$ would give $m^2\mid p$. It satisfies

$$
0<\beta'=\sqrt{p/r}\le1,\qquad0<\beta=\sqrt{pr}<\varepsilon X .
$$

By the prime number theorem for arithmetic progressions, $m:=|\mathcal F_X|\ge X/(9\log X)$ for $X\ge X_0$.

**Lemma 5 (no coincidences).** Let $\beta_1,\dots,\beta_\ell\in\mathcal F_X$ be distinct, and let $c_1,\dots,c_\ell$ be integers, not all zero, with $|c_j|<X/2$ for every $j$. Then $\sum_jc_jr(\beta_j)\ne0$. In particular distinct multisets of three elements of $\mathcal F_X$ have distinct sums $r_1+r_2+r_3$.

*Proof.* Suppose the sum vanishes, and take $i$ with $c_i\ne0$; then $0<|c_i|<X/2<p_i$, so $p_i\nmid c_i$. Write $r_j=\beta_j^2/p_j$ with distinct primes $p_j$. Multiplying by $\prod_jp_j$ gives

$$
c_i\beta_i^2\prod_{j\ne i}p_j=-\sum_{l\ne i}c_l\beta_l^2\prod_{j\ne l}p_j\in p_i\mathcal O_K .
$$

So $\mathfrak p_i'=(\beta_i')$ divides $c_i\beta_i^2\prod_{j\ne i}p_j$. It does not divide $p_j$ for $j\ne i$. It does not divide $\beta_i$, since $(\beta_i)=\mathfrak p_i\ne\mathfrak p_i'$. It does not divide $c_i$, since $p_i\nmid c_i$. This contradicts the primality of $\mathfrak p_i'$. For two different multisets of size $3$ the net coefficients satisfy $|c_j|\le3<X/2$. ∎

**Theorem 3.** There are $C$ and $M_0$ with $G_3(M)\le C\thinspace M^{-18/7}(\log M)^3$ for $M\ge M_0$. Enlarging $C$ makes it hold for all $M\ge2$.

*Proof.* Let $k$ be the largest integer with $\varepsilon^k\le M$, so $\varepsilon^{-2k}<\varepsilon^2M^{-2}$. Put $X=\lfloor(M^2/(71.45\thinspace\varepsilon^{11}))^{1/7}\rfloor\asymp M^{2/7}$.

*Pigeonhole.* $\mathcal F_X$ has at least $m^3/6$ multisets of size $3$. By Lemma 5 their sums are distinct, and they lie in $[3X,3\varepsilon^2X)$. So two of them, $T_1$ with the larger sum and $T_2$, satisfy

$$
0<e:=\sum_{T_1}r-\sum_{T_2}r\le\frac{3\varepsilon^2X}{m^3/6-1}\le C(\log X)^3X^{-2} .
$$

*Liouville.* List the six elements as $\beta_1,\dots,\beta_6$ with signs $\sigma_i=+1$ on $T_1$ and $-1$ on $T_2$. Then $e=A/\prod_j\beta_j'$ with $A=\sum_i\sigma_i\beta_i\prod_{j\ne i}\beta_j'\in\mathbb Z[\sqrt3]\setminus\lbrace0\rbrace$. Its conjugate $A'=\sum_i\sigma_i\beta_i'\prod_{j\ne i}\beta_j$ has $|A'|\le6(\varepsilon X)^5$. With $|A||A'|\ge1$ and $0<\prod\beta_j'\le1$ this gives $e\ge|A|\ge1/(6\varepsilon^5X^5)$.

*Rays.* For $\beta\in T_2$ take $\alpha=-\varepsilon^{-k}\beta$. Then $\alpha'=-\varepsilon^k\beta'<0$ and $\rho(\alpha)=\varepsilon^{-2k}r(\beta)>0$. For $\beta\in T_1$ take the companion $\tilde\alpha=-\sqrt3\alpha/g$, where $g=\gcd(3y,x)\in\lbrace1,3\rbrace$ for $\alpha=x+y\sqrt3$. Then $\tilde\alpha'=\sqrt3\alpha'/g<0$ and $\rho(\tilde\alpha)=-\rho(\alpha)$.

All six elements are primitive: units preserve primitivity, and $\tilde\alpha$ was divided by its content. Put $(s,t)=(y,x+2y)$. These are coprime integers, and both are positive. Indeed $\alpha'<0$ and $\alpha=\rho\alpha'$ give $s=(\alpha-\alpha')/(2\sqrt3)=|\alpha'|(1-\rho)/(2\sqrt3)$ and $t=(\tau'\alpha-\tau\alpha')/(2\sqrt3)=|\alpha'|(\tau-\tau'\rho)/(2\sqrt3)$, and $|\rho|<\varepsilon^4XM^{-2}<\tau^2=7-4\sqrt3$ for $M\ge M_0$, as shown below. So they are rays, and $s=(\alpha-\alpha')/(2\sqrt3)$. For a plain ray $|\alpha|<\varepsilon^{1-k}X$ and $|\alpha'|\le\varepsilon^k$; for a companion both absolute values are at most $\sqrt3$ times those of the plain element. So $s\le\sqrt3(\varepsilon^{1-k}X+\varepsilon^k)/(2\sqrt3)=(\varepsilon^{1-k}X+\varepsilon^k)/2\le M$ for $M\ge M_0$, since $\varepsilon^k\le M$. Moreover $|\rho_i|\le\varepsilon^{2-2k}X<\varepsilon^4XM^{-2}$, which is below $0.015947$ for $M\ge M_0$. So Lemma 4(4) applies, $|u_i|\le6.664|\rho_i|$ is tiny, $t<s$ and $H=s\le M$.

*Admissibility.* $\sum\rho_i=-\varepsilon^{-2k}e$, and since $a<0$, $a\sum\rho_i=|a|\varepsilon^{-2k}e$. By Lemma 4(4),

$$
\sum u_i\ge2|a|\varepsilon^{-2k}e-12.828\sum\rho_i^2\ge\frac{2|a|\varepsilon^{-2k}}{6\varepsilon^5X^5}-76.968\thinspace\varepsilon^{4-4k}X^2 .
$$

This is $\ge0$ when $\varepsilon^{2k}\ge71.45\thinspace\varepsilon^9X^7$. That follows from $\varepsilon^{2k}>M^2/\varepsilon^2$ and the choice of $X$.

*Deficit.* By Lemma 4(4), $\frac12\sum u\le|a||\sum\rho|+\frac12\sum|E_i|\le|a||\sum\rho|+0.39\sum\rho_i^2$, because $ab<0$, and $\sum g(u_i)\le\frac12\sum u_i^2\le22.3\sum\rho_i^2$. So $V=\frac12\sum u+\sum g(u_i)\le|a||\sum\rho|+23\sum\rho_i^2$, and with $\sum\rho_i^2<6\varepsilon^{4-4k}X^2<6\varepsilon^8X^2M^{-4}$,

$$
V\le|a|\varepsilon^2M^{-2}e+138\thinspace\varepsilon^8X^2M^{-4}\le C\bigl(M^{-2}X^{-2}(\log X)^3+X^2M^{-4}\bigr)\le C\thinspace M^{-18/7}(\log M)^3 ,
$$

and $G_3(M)\le V/2$. For $M<M_0$ use $G_3=\frac12\Delta_6\le3$. ∎

**Remark 5.1 (even $N$).** The same proof with multisets of size $h=N/2$ works for every even $N\ge4$ at $\theta_0=\frac\pi6$. The net coefficients are at most $h$, and the Liouville bound is $e\ge1/(N\varepsilon^{N-1}X^{N-1})$. With $X\asymp M^{2/(N+1)}$ it gives $\Delta_N(M)\le CM^{-2-(N-2)/(N+1)}(\log M)^{N/2}$. For $N=4$ this is $M^{-12/5}$ up to logarithms, against the lower bound $M^{-16/5}$ and the computed slope $-3.20$.

**Why this stops at $18/7$.** Pigeonhole finds a small difference of two $3$-sums but cannot place it in the window $[cX^2M^{-2},CX^2M^{-2}]$ that admissibility and optimality require. The Liouville bound is used only to make the difference large enough. Reaching $24/7$ needs the six-fold sums $\sum\pm\rho_i$ to be equidistributed at scale $M^{-24/7}$ among only about $M^{2/7}$ candidate rays. Neither the pigeonhole principle nor the Fourier bounds at hand give this. With square-root cancellation in every angular sum, the Fourier method would give only $M^{-3}$.

## 6. More settings and other numbers of angles

- **$n\ge4$ settings.** The half-angle tangent $\tan\frac\pi{4n}$ is quadratic only for $n=2$ and $n=3$, so Theorem 1 does not apply. Only weak bounds are at hand (a sketch, not used elsewhere). Either $\sum\theta_i>\pi$, and then $-\operatorname{Re}\prod w_i\ge1$ gives $V\ge cM^{-N}$. Or $\sum\theta_i=\pi$, and then Liouville's inequality for $\tau$ of degree $d$ gives $V\ge cM^{-2d}$. Neither is near the exponent $\frac{8n}{2n+1}$ that the count suggests.
- **Three angles.** For $N=3$ at $\theta_0=\frac\pi6$ the lower bound $M^{-3}$ is proved. The exact minima at the computed caps $10\le M\le640$ give $\Delta_3M^3\in[3.28,23.8]$. This is consistent with the exponent $3$, but no upper bound of this order is proved.

## 7. Why $N=2$ is rigid

For $N=2$ the numerator $A=\operatorname{Tr}(\alpha_1\alpha_2')$ is fixed by conjugation. For $\theta_0=\frac\pi6$ it equals $2s_1s_2-4s_1t_2-4s_2t_1+2t_1t_2$, an even integer. So $\rho_1+\rho_2$ is an integer over $\alpha_1'\alpha_2'\asymp M^2$, and the excess angle cannot fall below $M^{-2}$.

For $N\ge3$, $A$ is a genuinely irrational element of $\mathbb Z[\sqrt3]$. Integrality then only gives $|A|\ge1/|A'|$, and $|A'|$ is small. This is exactly the counting exponent.

The identity $3Y^2-X^2=4\det(g_1,g_2)^2-\frac12(F(g_1)\tilde F(g_2)+F(g_2)\tilde F(g_1))$ holds, where $g_1g_2=X+\mathrm iY$, $F=t^2-4st+s^2$ and $\tilde F=s^2+4st+t^2$. The program verifies it on a grid that proves a polynomial identity of degree $\le2$ per variable. The proof above does not need it; the trace formula is the shorter route.

On the computed optima $|\mathcal N(A)|$ ranges from $12$ to about $2\cdot10^5$ and shows no growth with $M$: $-12$ ($M=320$), $-48$ ($M=5$ and $2560$), $-192$ ($M=448$), $4356$ ($M=1280$), $4212$ ($M=16000$). So the integrality step (3.2) loses at most a bounded factor on these optima.

## 8. Computations

The program [height-capped-chained-gap-exponent.py](height-capped-chained-gap-exponent.py) has six parts.

**A. Constants.** All numerical inequalities of Lemma 4 and Theorem 2 are checked. Grids check the analytic estimates of Lemma 4 as well; the text proves them. Identity (a) of Lemma 2 is checked exactly in $\mathbb Q(\sqrt3)$ on sample rays.

**B. Exact minima of $G_3(M)$** for $1\le M\le40$ and $M\in\lbrace48,64,80,100,128,160,200,256,320,448,640,896,1280,1800,2048,2560,3600,5120,8800,12000,16000\rbrace$. The search is exhaustive by the following argument.

- By Lemma 1, a tuple with $V\le V_0$ uses only rays with $g(u)\le V_0$, where $V_0$ is the exact deficit of a seed configuration. The window of all such rays is enumerated.
- All $6$-multisets of the window are searched by meet-in-the-middle over pairs of $3$-multisets.
- Float sums are used only to discard pairs with $\sum u<-10^{-11}$, or with cost above the float minimum plus $10^{-12}$. The costs are evaluated as $2\sin(\theta_0+\frac u2)\sin\frac u2$ and $g$ by a cancellation-free formula, so all rounding errors are below $10^{-14}$. The window filter uses the relative margin $10^{-6}$.
- Every remaining candidate, including all with $|\sum u|\le10^{-11}$, is decided by exact rational cosines and the exact angle test.

Results:

- $I_3(4)=\frac{37}{85}$ and $I_3(5)=\frac{917}{2210}$, the latter attained by $(3,1)^2(4,1)^3(5,1)$, as in the book.
- $G_3$ is nonincreasing.
- $G_3(M)\ge0.0419M^{-24/7}$ for all listed $M$.
- $\sum\rho=A/B$ and $\mathcal N(A)\in\mathbb Z\setminus\lbrace0\rbrace$ on every optimum.
- The realisation inequalities of Proposition 0 hold.
- $G_3M^{24/7}\in[9.51,45.35]$ over the $42$ computed caps with $20\le M\le16000$. Examples: $M=2560$: $2.194\cdot10^{-11}$; $M=3600$: $1.499\cdot10^{-11}$; $M=16000$: $9.338\cdot10^{-14}$.

**C. $\Delta_2$** for $1\le M\le60$ and $M=100,200,400,800$: $0.5225\thinspace M^{-2}\le\Delta_2\le17\thinspace M^{-2}$, and $\min\Delta_2M^2=0.58685\ldots$ at $M=49$. The trace in the optimum is even and nonzero.

**D. $\Delta_3$** for $1\le M\le12$ and $M=20,\dots,640$: $\Delta_3\ge0.0974M^{-3}$, and $\Delta_3M^3\in[3.28,23.8]$ for $M\ge10$.

**E. Theorem 3** with its own constants at $M=10^{12}$ and $10^{16}$ ($X=184$ and $2557$, with $|\mathcal F_X|=4$ and $40$). The program checks exactly:

- the normalisation of $\mathcal F_X$ and the distinctness of all triple sums (Lemma 5);
- the pigeonhole and Liouville bounds;
- coprimality and heights $\le M$, and the angle condition;
- $V\ge0.0838M^{-24/7}$.

The constants are far from optimal at these sizes ($V\approx10^{20}M^{-24/7}$); the point is the asymptotic exponent.

**F.** The trace formula and the norm-form identity of Section 7 are checked on the grid $\lbrace-2,\dots,2\rbrace^4$, which proves identities of degree $\le2$ in each variable.

A second reader recomputed the minima with separate programs: $\Delta_2$ for $M\le60$, $\Delta_3$ for $M\le12$ and $\Delta_6$ for $M\le20$ in exact arithmetic, and nine larger caps up to $M=16000$ with 60 digits. That reader also tested Theorem 1 for $\tau=\frac{3-\sqrt5}2$ and $\tau=2\sqrt2-\frac52$ with $N=2,3,4$ up to $M=1000$, and found that the bound fails, as Remark 3.1 predicts, for $\tau=\sqrt3-\frac32$ in the other branch.

## 9. Literature

- The chained inequalities are due to P. Pearle, Phys. Rev. D 2 (1970) 1418, and S. L. Braunstein and C. M. Caves, Ann. Phys. 202 (1990) 22–56. The unrestricted quantum value $n(1-\cos\frac\pi{2n})$ is in S. Wehner, Phys. Rev. A 73 (2006) 022110. These references are taken from the book.
- The tools are classical: the norm of a nonzero algebraic integer is a nonzero rational integer (Liouville-type argument); Lagrange's theorem on periodic continued fractions of quadratic irrationals; quadratic reciprocity; class number $1$ of $\mathbb Q(\sqrt3)$; and the prime number theorem for arithmetic progressions (de la Vallée Poussin, 1896).
- No source for the problem with a cap on the height was found. The search was short, and no priority is claimed. The proofs here have not been checked by a proof assistant.

## 10. What remains open

1. The upper bound $G_3(M)\ll_\varepsilon M^{-24/7+\varepsilon}$, and more generally $\Delta_N\ll M^{-4N/(N+1)+\varepsilon}$ for even $N\ge4$ in the positive branch. The computations support it. Proving it would need equidistribution of $\sum\pm\rho_i$ at scale $M^{-4N/(N+1)}$.
2. Any nontrivial bound for $n\ge4$, where $\tan\frac\pi{4n}$ has degree $\ge4$.
3. Upper bounds for odd $N$ beyond the trivial $CM^{-2}$.
4. An explicit constant in Theorem 3, which requires an explicit prime number theorem for $p\equiv1\pmod{12}$.
