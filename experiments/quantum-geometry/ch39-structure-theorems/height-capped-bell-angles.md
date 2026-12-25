# Bell scores when every angle has bounded height

Four unit vectors reach the CHSH score $2\sqrt2$ only if three of the four measured pairs enclose the angle $45^\circ$ and the fourth its supplement $135^\circ$. The half-angle tangent $\sqrt2-1$ of $45^\circ$ is irrational. Suppose that every measured angle must have a rational half-angle tangent $t/s$ with $s,t\le M$. The best score is then a staircase in $M$. For CHSH and $M\ge3$ it rises exactly at $M=3,7,17,41,99,\dots$, and each step is an explicit quotient of Pell numbers. This note gives a short proof of this known formula and shows that the same staircase governs a cap on the denominators of the cosine and the sine. Then it asks whether the staircase of every such problem follows the continued fraction of the ideal tangent. It does not. For the chained inequality with three settings per side the best score already rises at $M=5$, which is not the height of a convergent or an intermediate convergent. For large $M$ no optimal configuration is built from such fractions alone, and the gap to the quantum value closes more slowly than for CHSH. What decides between the two behaviours is the position of the algebraic conjugate of the ideal tangent.

## 1. The question

[Section 39.12](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch39-s42-rfog-axioms-foveal-connection-and-rational-bell-tsirelson.md) of *Geometric Intuition for Quantum Computing* studies Bell inequalities with rational measurement angles. Its remark "Which quantity carries the cap: four readings and published Bell data" lists four ways to bound the complexity of the angles. In Reading 2 each jointly measured pair of directions must have a relative angle $\theta$ with $\tan(\theta/2)=t/s$, where $s,t$ are coprime and at most $M$. The largest CHSH score under this cap is

$$
\tfrac{14}5\ (3\le M\le6),\qquad\tfrac{82}{29}\ (7\le M\le16),\qquad\tfrac{478}{169}\ (17\le M\le40),\ \dots
$$

The general formula is proved in [Appendix G.10](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/appendix-g.md) of the book. A theorem in Section 39.12.2 of the book, "Maximum squared planar rational CHSH score at a given hypotenuse cutoff", caps the hypotenuse of a single Pythagorean triple instead and finds the same numbers.

This raises three questions.

- Why does the same staircase appear for two different caps, and does the second cap really need a single triple?
- The steps of the CHSH staircase come from the continued fraction of $\tan\frac\pi8=\sqrt2-1$. Do other Bell expressions follow the continued fraction of their own ideal half-angle tangent?
- How fast does the gap to the quantum value close, in general?

Theorems 1 and 2 answer the first question. Theorem 3 answers the second in the negative for the chained inequality with three settings per side. Theorem 4 treats all ideal angles whose half-angle tangent is a quadratic irrational and answers the third question up to the exact exponent in one of its two cases.

## 2. Definitions

**Rays and heights.** A *ray* is a pair $z=(s,t)$ of coprime integers $s,t\ge0$. Its *angle* is $\theta(z)=2\arctan(t/s)\in[0,\pi]$, with $\theta(0,1)=\pi$, and its *height* is $\max(s,t)$. Different rays have different angles, and

$$
\cos\theta(s,t)=\frac{s^2-t^2}{s^2+t^2},\qquad\sin\theta(s,t)=\frac{2st}{s^2+t^2}.
$$

$\mathcal R_M$ is the finite set of the angles of all rays of height at most $M$. If $\theta$ belongs to $(s,t)$, then $\pi-\theta$ belongs to $(t,s)$. So $\mathcal R_M$ is closed under taking supplements.

**Pell numbers.** $P_0=0$, $P_1=1$, $P_{k+1}=2P_k+P_{k-1}$, and $H_k=P_k+P_{k-1}$ for $k\ge1$. The first values are $P_1,P_2,\dots=1,2,5,12,29,70,169,\dots$ and $H_1,H_2,\dots=1,3,7,17,41,99,239,\dots$

**The two Bell sums.** Let $a_0,a_1,b_0,b_1$ be unit vectors in a real inner product space, and let $\theta_{ij}\in[0,\pi]$ be the angle between $a_i$ and $b_j$. The CHSH sum is

$$
S=a_0\cdot b_0+a_0\cdot b_1+a_1\cdot b_0-a_1\cdot b_1 .
$$

For $n\ge2$ and unit vectors $a_1,\dots,a_n,b_1,\dots,b_n$ in $\mathbb R^3$ the chained sum is

$$
S_n=\sum_{j=1}^na_j\cdot b_j+\sum_{j=1}^{n-1}b_j\cdot a_{j+1}-b_n\cdot a_1 .
$$

Its $2n$ pairs are the *measured pairs*. In the notation of the book $I_n=n-\frac12S_n$. Local models satisfy $I_n\ge1$, and the least quantum value is $n(1-\cos\frac\pi{2n})$. For $n=2$ the chained sum is a CHSH sum. $S_n^\ast(M)$ denotes the largest value of $S_n$ over all configurations in $\mathbb R^3$ whose $2n$ measured pairs all have angles in $\mathcal R_M$.

**Jumps.** For a maximum that depends on the cap $M$, a *jump* is a value $M\ge2$ at which the maximum for $M$ is larger than the maximum for $M-1$.

**Convergents.** Let $h_j/k_j$ be the convergents of the continued fraction $[c_0;c_1,c_2,\dots]$ of an irrational number. The fractions $(h_{j-1}+ih_j)/(k_{j-1}+ik_j)$ with $0<i<c_{j+1}$ are its *intermediate convergents*. For the numbers $\tau\in(0,1)$ below, a fraction $t/s$ is identified with the ray $(s,t)$. The height of a convergent is its denominator.

**Quadratic irrationals.** Let $\tau$ be a quadratic irrational, $K=\mathbb Q(\tau)=\mathbb Q(\sqrt d)$ with a squarefree integer $d>1$, and let a prime denote the conjugation of $K$. For a ray $z=(s,t)$ put

$$
\alpha(z)=t-s\tau,\qquad\alpha'(z)=t-s\tau',\qquad\rho(z)=\frac{\alpha(z)}{\alpha'(z)} .
$$

The number $\alpha(z)$ is small when $t/s$ is close to $\tau$. The product $\alpha\alpha'$ is the *norm form*, a quadratic form in $s$ and $t$ with rational coefficients. Up to sign there is exactly one pair of coprime integers $(s^\ast,t^\ast)$ for which $t^\ast-s^\ast\tau$ is a rational multiple of $\sqrt d\thinspace \alpha(z)$. If it can be chosen with $s^\ast,t^\ast\ge0$, the ray $z^\ast=(s^\ast,t^\ast)$ is the *companion* of $z$. Conjugation changes the sign of $\sqrt d$, so $\rho(z^\ast)=-\rho(z)$. Two examples:

$$
\tau=\sqrt5-2:\ z^\ast\sim(2s+t,\,s-2t),\qquad\tau=\tfrac{\sqrt3-1}2:\ z^\ast\sim(s+2t,\,s-t),
$$

where $\sim$ means that common factors are removed.

**Constants.** In statements about large $M$ the letters $c,C,M_0$ stand for positive constants that depend only on $\tau$ and on the number of angles. They are not computed, and in proofs they may change from line to line.

## 3. Results

**Theorem 1 (cap on the height).** Let $M\ge3$ and let $k\ge2$ be the index with $H_k\le M<H_{k+1}$. If all four angles $\theta_{ij}$ lie in $\mathcal R_M$, in a space of any dimension $\ge2$, then

$$
|S|\le S^\ast:=\frac{2H_{2k-1}}{P_{2k-1}},\qquad 8-(S^\ast)^2=\frac4{P_{2k-1}^2}. \tag{1}
$$

- Equality $S=S^\ast$ holds if and only if two of the four angles $\theta_{00},\theta_{01},\theta_{10},\pi-\theta_{11}$ belong to the ray $(P_k,P_{k-1})$ and the other two belong to $(H_k,H_{k-1})$. Then $\theta_{11}=\theta_{00}+\theta_{01}+\theta_{10}$, and the four vectors lie in one plane. All six tables of this kind occur.
- $S^\ast$ is also the largest value of $\cos\theta_1+\cos\theta_2+\cos\theta_3-\cos\theta_4$ over all $\theta_i\in\mathcal R_M$ with $\theta_4\le\theta_1+\theta_2+\theta_3$.
- $(98/29)^2\le M^4\bigl(8-(S^\ast)^2\bigr)<(578/29)^2$.
- For $M=1$ the maximum of $|S|$ is $2$. For $M=2$ it is $\frac{12}5$ in dimension at least $3$.

So the jumps are $M=2$ in dimension at least $3$, and $M=3,7,17,41,99,\dots$

**Theorem 2 (cap on the denominators).** Let $C\ge5$ be an integer and let $k\ge2$ be the index with $P_{2k-1}\le C<P_{2k+1}$. Suppose that for each of the four pairs both $\cos\theta_{ij}$ and $\sin\theta_{ij}$ are rational, with least common denominator at most $C$. Then $|S|\le2H_{2k-1}/P_{2k-1}$, with the same equality cases as in Theorem 1.

The four angles may come from four different Pythagorean triples, and it is not assumed that the vectors lie in one plane. For $C\le4$ the only such angles are $0$, $\frac\pi2$ and $\pi$, and the maximum of $|S|$ is $2$.

**Theorem 3 (chained inequality with $n=3$).**

1. The number $\tan\frac\pi{4n}$, the half-angle tangent of the ideal step $\frac\pi{2n}$, is a quadratic irrational only for $n=2$ and $n=3$. For $n=3$ it is $2-\sqrt3=[0;3,1,2,1,2,\dots]$.
2. $S_3^\ast(4)=\frac{436}{85}$ and $S_3^\ast(5)=\frac{5713}{1105}>\frac{436}{85}$. The six angles, with the angle of the closing pair $(a_1,b_n)$ replaced by its supplement, belong to the rays $(4,1)^4,(3,1)^2$ in the first case and $(4,1)^3,(3,1)^2,(5,1)$ in the second, where an exponent says how often a ray is used. No other choice of six rays gives these values. So the maximum jumps at $M=5$, and $5$ is not the height of a convergent or an intermediate convergent of $2-\sqrt3$.
3. For $M\ge M_0$ we have $c\thinspace M^{-26/7}\le3\sqrt3-S_3^\ast(M)\le C\thinspace M^{-11/5}$. In particular $M^4\bigl(3\sqrt3-S_3^\ast(M)\bigr)\to\infty$, whereas for CHSH the product $M^4(2\sqrt2-S^\ast)$ stays between two positive constants.
4. For $M\ge M_0$ every optimal configuration for $S_3$ contains a measured pair whose ray satisfies $|t^2-4st+s^2|\ge c\thinspace M^{1/60}$. In particular it does not consist only of convergents and intermediate convergents of $2-\sqrt3$.

The general statement behind Theorems 1 and 3 concerns sums of cosines. Let $0<\theta_0<\frac\pi2$ and $N\ge2$, and let

$$
\Delta(M)=N\cos\theta_0-\max\Bigl\lbrace\sum_{i=1}^N\cos\theta_i\ :\ \theta_i\in\mathcal R_M,\ \sum_{i=1}^N\theta_i\ge N\theta_0\Bigr\rbrace . \tag{2}
$$

A choice of $N$ rays whose angles have sum at least $N\theta_0$ is called *admissible*. An admissible choice of rays of height at most $M$ that attains the maximum in (2) is called *optimal* at $M$. CHSH leads to $N=4$, $\theta_0=\frac\pi4$, and $S_3$ leads to $N=6$, $\theta_0=\frac\pi6$ (Sections 4 and 10). We assume

$$
1+\cos\theta_0>(\pi-\theta_0)\sin\theta_0 . \tag{3}
$$

This holds for $0<\theta_0\le\frac\pi4$ and up to about $46.44^\circ$. Under this condition $\Delta(M)\ge0$, by (12) and (13) below.

**Theorem 4 (all quadratic targets).** Let $\theta_0$ satisfy (3), let $\tau=\tan\frac{\theta_0}2$ be a quadratic irrational, and let $N\ge2$. Then $\Delta(M)\ge cM^{-4}$ for all $M$.

- **(a)** Suppose that $(\tau'-\tau)(1+\tau\tau')\le0$ and that $N$ is even. Then $\Delta(M)\le CM^{-4}$. Apart from finitely many exceptions, the jumps of the maximum in (2) are exactly the terms of finitely many integer sequences with $h_{k+1}=(\eta+\eta^{-1})h_k-h_{k-1}$, where $\eta>1$ is a unit of norm $1$ in $K$ with $\eta(\mathbb Z+\mathbb Z\tau)=\mathbb Z+\mathbb Z\tau$. For $N=4$ and $M\ge M_0$ the optimal choice is unique up to order. It is $(z,z,z^\ast,z^\ast)$, where $z$ has the least $|\rho(z)|$ among all rays for which $z$ and $z^\ast$ both have height at most $M$. Equality $\tau\tau'=-1$ holds if and only if $\tan\theta_0$ is rational. In this case $z^\ast$ is the mirror image of $z$, that is $\theta(z^\ast)=2\theta_0-\theta(z)$, and the maximum for $N=4$ is $4\cos\theta_0\cos(\theta(z)-\theta_0)$.
- **(b)** Suppose that $(\tau'-\tau)(1+\tau\tau')>0$. Then $\Delta(M)\ge c\thinspace M^{-4+2/(N+1)}$ for every $N\ge2$, and $\Delta(M)\le C\thinspace M^{-11/5}$ for every even $N\ge4$. For even $N\ge4$ and $M\ge M_0$ every optimal choice contains a ray whose norm form is at least $c\thinspace M^{1/(10N)}$ in absolute value.

**The sign in Theorem 4.** Put $\varphi=\arctan\tau=\theta_0/2$ and $\varphi'=\arctan\tau'$. For $\tau\tau'\ne-1$ the sign of $(\tau'-\tau)(1+\tau\tau')$ is the sign of $\tan(\varphi'-\varphi)$, and for $\tau\tau'=-1$ the directions of slope $\tau$ and $\tau'$ are perpendicular. So the theorem compares two directions in the plane of the pairs $(s,t)$, the direction of slope $\tau$ and the direction of its conjugate slope. For CHSH $\tau=\sqrt2-1$ and $\tau'=-\sqrt2-1$, with $\tau\tau'=-1$. The two directions are perpendicular, and we are in case (a). For $S_3$ we have $\tau=2-\sqrt3$ and $\tau'=2+\sqrt3$. The conjugate direction lies at $+60^\circ$ from the first, and we are in case (b).

**A remark on words.** Even for CHSH the staircase does not rise at the heights of the convergents of $\sqrt2-1=[0;2,2,2,\dots]$. These are $P_{k-1}/P_k$, with heights $2,5,12,29,\dots$, and for $M\ge3$ nothing happens there. The jumps are at the heights $H_k$ of the intermediate convergents

$$
\frac{H_{k-1}}{H_k}=\frac{P_{k-2}+P_{k-1}}{P_{k-1}+P_k}.
$$

## 4. One inequality carries the geometry

**Lemma 1.** For unit vectors $x,y,w$ with angles $\alpha=\angle(x,y)$ and $\beta=\angle(y,w)$ we have $\angle(x,w)\le\alpha+\beta$. If $\alpha,\beta>0$, $\alpha+\beta<\pi$ and equality holds, then $x,y,w$ lie in one plane.

*Proof.* If $\alpha+\beta\ge\pi$, the inequality is trivial. Otherwise write $x=\cos\alpha\thinspace y+\sin\alpha\thinspace x_1$ and $w=\cos\beta\thinspace y+\sin\beta\thinspace w_1$ with unit vectors $x_1,w_1$ orthogonal to $y$. Then $x\cdot w\ge\cos\alpha\cos\beta-\sin\alpha\sin\beta=\cos(\alpha+\beta)$. If both sines are positive, equality forces $w_1=-x_1$. ∎

Put $\theta_1=\theta_{00}$, $\theta_2=\theta_{01}$, $\theta_3=\theta_{10}$ and $\theta_4=\pi-\theta_{11}$. If the four $\theta_{ij}$ lie in $\mathcal R_M$, so do $\theta_1,\dots,\theta_4$, and $S=\sum_{i=1}^4\cos\theta_i$. Go from $a_1$ through $b_0$ and $a_0$ to $b_1$. Lemma 1 gives $\theta_{11}\le\theta_{10}+\theta_{00}+\theta_{01}$, that is, $\sum_i\theta_i\ge\pi$. With $u_i=\theta_i-\frac\pi4\in[-\frac\pi4,\frac{3\pi}4]$ this reads

$$
\sum_{i=1}^4u_i\ge0,\qquad\mathcal C:=\sqrt2\,(2\sqrt2-S)=\sum_{i=1}^4(1-\cos u_i+\sin u_i). \tag{4}
$$

Conversely, let $\sum_iu_i=0$. Place $a_1,b_0,a_0,b_1$ on a circle at the angles $0$, $\theta_3$, $\theta_3+\theta_1$ and $\theta_3+\theta_1+\theta_2=\pi-\theta_4$. This realises the four angles in a plane. If moreover all $\theta_i$ lie in $(0,\pi)$, then every configuration with these angles is planar. For both uses of Lemma 1 are then equalities with sums below $\pi$. So $a_1,b_0,a_0$ lie in one plane and $a_1,a_0,b_1$ lie in one plane, and $a_0,a_1$ are linearly independent because their angle $\theta_3+\theta_1$ lies strictly between $0$ and $\pi$.

Replacing $a_0,a_1$ by $-a_0,-a_1$ changes every angle into its supplement and $S$ into $-S$. So it suffices to bound $S$ from above. The upper bounds in Sections 5 and 6 use only $\theta_i\in\mathcal R_M$ and $\sum_i\theta_i\ge\pi$. They therefore also apply to the second item of Theorem 1, in which $\pi-\theta_4$ plays the part of our $\theta_4$.

For the chained sum we need the converse in general.

**Lemma 2.** Let $\ell_1,\dots,\ell_m,L\in[0,\pi]$ with $\max_i\ell_i\le L\le\sum_i\ell_i\le\pi$. Then there are unit vectors $v_0,\dots,v_m\in\mathbb R^3$ whose consecutive angles are $\ell_1,\dots,\ell_m$ in some order and with $\angle(v_0,v_m)=L$.

*Proof.* Order the $\ell_i$ decreasingly. Let $A(\psi)$ be the rotation by $\psi$ about the third axis and $B(\ell)$ the rotation by $\ell$ about the second. Put $v_0=e_3$ and

$$
v_j=A(\psi_1)B(\ell_1)A(\psi_2)B(\ell_2)\cdots A(\psi_j)B(\ell_j)e_3 .
$$

Then $v_{j-1}\cdot v_j=e_3\cdot B(\ell_j)e_3=\cos\ell_j$, because $A(\psi_j)$ fixes $e_3$. The end angle $\angle(v_0,v_m)$ is a continuous function of $(\psi_1,\dots,\psi_m)$. If all $\psi_i=0$, the chain is straight and the end angle is $\sum_i\ell_i\le\pi$. If $\psi_1=0$ and all other $\psi_i=\pi$, the identity $A(\pi)B(\ell)=B(-\ell)A(\pi)$ shows that the chain is a planar zigzag with end angle $\ell_1-\ell_2+\ell_3-\cdots\in[0,\ell_1]$. The parameter space is connected, so the value $L$ is taken. ∎

## 5. Proof of Theorem 1

### 5.1 Exact positions of the rays

Let $\omega=\sqrt2-1=\tan\frac\pi8$, so $1/\omega=\sqrt2+1$ and $\omega'=-1/\omega$. As in Section 2, with $\tau=\omega$, put $\alpha(z)=t-s\omega$ and $\alpha'(z)=t+s(1+\sqrt2)>0$. For $u=\theta(z)-\frac\pi4$ the subtraction formula gives

$$
\tan\frac u2=\frac{t-s\omega}{s+t\omega}=\frac{\alpha(z)}{\omega\,\alpha'(z)} . \tag{5}
$$

Fix $k\ge2$ and write $p=P_k$, $q=P_{k-1}$, $r=q/p$. For $k=2$ we have $r=\frac12$, and passing from $k$ to $k+1$ replaces $r$ by $1/(2+r)$. This map sends $[\frac25,\frac12]$ into itself, so $\frac25\le r\le\frac12$ always. Put

$$
e_1=(p,q),\qquad e_2=(p+q,\,p-q)=(H_k,H_{k-1}),
$$

and note $P_{k+1}=2p+q$ and $H_{k+1}=3p+q$. Three facts are needed.

- $\alpha(e_1)=(-\omega)^k$ and $\alpha'(e_1)=\omega^{-k}$. For $k=1$ the first formula says $0-\omega=-\omega$. The step is $P_k-\omega P_{k+1}=(1-2\omega)P_k-\omega P_{k-1}=-\omega(P_{k-1}-\omega P_k)$, because $1-2\omega=\omega^2$. The second formula is the conjugate of the first.
- $\alpha(e_2)=(p-q)-(p+q)\omega=(2-\sqrt2)p-\sqrt2\thinspace q=-\sqrt2\thinspace \alpha(e_1)$, and by conjugation $\alpha'(e_2)=\sqrt2\thinspace \alpha'(e_1)$.
- $\det(e_1,e_2)=p^2-2pq-q^2=-\alpha(e_1)\alpha'(e_1)=\pm1$. So $e_1,e_2$ is a basis of $\mathbb Z^2$.

Let $T=\omega^{2k-1}$ and $\delta=2\arctan T\in(0,\frac\pi4)$. By (5) $\tan\frac{u(e_1)}2=(-1)^kT=-\tan\frac{u(e_2)}2$, so

$$
u(e_1)=(-1)^k\delta=-u(e_2).
$$

Now write an arbitrary ray as $z=xe_1+ye_2$ with coprime integers $x,y$, and define its *position*

$$
X(z)=\frac{\tan(u(z)/2)}{\tan(u(e_2)/2)}=\frac{\sqrt2\,y-x}{\sqrt2\,y+x},\qquad\sqrt2\,y+x=\frac{\alpha'(z)}{\alpha'(e_1)}>0 . \tag{6}
$$

Thus $X(e_1)=-1$ and $X(e_2)=1$. For $w:=e_1+e_2=(P_{k+1},P_k)$ we get $X(w)=\omega^2=3-2\sqrt2$. These numbers do not depend on $k$.

**Lemma 3.** For the rays of height at most $M$, where $M<H_{k+1}$:

- (i) No ray has $u=0$.
- (ii) The only ray with $-1<X<1$ is $w$, and it is present if and only if $P_{k+1}\le M$.
- (iii) $X=1$ only for $e_2$, and $X=-1$ only for $e_1$.
- (iv) If $X<-1$, then $X\le-X_0$ with $X_0=\frac{4+\sqrt2}{4-\sqrt2}>2.093$.

*Proof.* (i) $\omega$ is irrational. (iii) $X=\pm1$ means $x=0$ or $y=0$.

(ii) Since $\sqrt2\thinspace y+x>0$, we have $X<1$ if and only if $x>0$, and $X>-1$ if and only if $y>0$. So $x,y\ge1$, and the first coordinate of $z$ is $s=xp+y(p+q)$. If $(x,y)\ne(1,1)$, then $s\ge\min\bigl(2p+(p+q),\thinspace p+2(p+q)\bigr)\ge3p+q=H_{k+1}>M$.

(iv) $X<-1$ means $y<0$. Put $y=-m$ with $m\ge1$. Then $x>\sqrt2\thinspace m$ and $|X|=f(x/m)$ with $f(\xi)=\frac{\xi+\sqrt2}{\xi-\sqrt2}$, which decreases on $(\sqrt2,\infty)$. From $s=xp-m(p+q)\le M<3p+q$ we get $x<3+r+m(1+r)$. For $m=1$ this gives $x<4+2r\le5$, so $x\le4$ and $|X|\ge f(4)=X_0$. For $m\ge2$ it gives $\frac xm<(1+r)+\frac{3+r}m\le\frac32+\frac74<4$, so $|X|>f(4)$. ∎

### 5.2 The value

Let $n=2k-1$. By induction $(1+\sqrt2)^n=H_n+P_n\sqrt2$. Since $n$ is odd, $\omega^n=P_n\sqrt2-H_n$, and the product of the two numbers is $2P_n^2-H_n^2=1$. With $T=\omega^n$,

$$
\cos\delta=\frac{1-T^2}{1+T^2}=\frac{\omega^{-n}-\omega^n}{\omega^{-n}+\omega^n}=\frac{H_{2k-1}}{\sqrt2\,P_{2k-1}},\qquad\sin\delta=\frac1{\sqrt2\,P_{2k-1}} . \tag{7}
$$

The choice $e_1,e_1,e_2,e_2$ has $\sum_iu_i=0$ and

$$
S=2\cos(\tfrac\pi4+\delta)+2\cos(\tfrac\pi4-\delta)=2\sqrt2\cos\delta=S^\ast .
$$

All coordinates of $e_1$ and $e_2$ are at most $H_k\le M$, so by Section 4 the value $S^\ast$ is attained in the plane, for each of the $\binom42=6$ ways to place the two rays $e_1$. Moreover $8-(S^\ast)^2=8\sin^2\delta=4/P_{2k-1}^2$.

By (4) the inequality $S\ge S^\ast$ is equivalent to $\mathcal C\le B$ with $B:=4(1-\cos\delta)$. So Theorem 1 follows from the next claim.

> **Claim.** If the four rays have height at most $M$ and $\sum_iu_i\ge0$, then $\mathcal C\ge B$, with equality only for the choice $e_1,e_1,e_2,e_2$.

Since $T\le\omega^3=5\sqrt2-7$, we have $\delta<0.1419$ and $B\le2\delta^2<0.0403$.

### 5.3 The ray $w$ is not used

By Lemma 3 every $|u_i|\ge\delta$. Put $\lambda=\sin\delta/\delta\in(0,1)$ and

$$
c(u)=1-\cos u+\sin u-\lambda u-(1-\cos\delta),
$$

so that $c(\pm\delta)=0$. On $[-\frac\pi4,\frac\pi4]$ we have $c''(u)=\cos u-\sin u\ge0$, with equality only at $\frac\pi4$. So $c$ is strictly convex there and $c(u)>0$ for $\delta<|u|\le\frac\pi4$. On $[\frac\pi4,\frac{3\pi}4]$ we have $c''\le0$. There $c$ is positive at both ends, because

$$
c(\tfrac{3\pi}4)\ge1+\sqrt2-\tfrac{3\pi}4-\tfrac B4>0.058-0.011>0 ,
$$

so $c>0$ in between. Hence

$$
\mathcal C=\sum_ic(u_i)+\lambda\sum_iu_i+B\ge B .
$$

Equality forces every $u_i=\pm\delta$ and $\sum_iu_i=0$, that is, two rays $e_1$ and two rays $e_2$.

### 5.4 The ray $w$ is used $m\ge1$ times

Suppose $\mathcal C\le B$. We derive a contradiction. Let $G(u)=1-\cos u+\sin u-u$, so that $\mathcal C=\sum_iu_i+\sum_iG(u_i)$. The derivative $G'(u)=\sin u+\cos u-1$ is negative on $[-\frac\pi4,0)$, positive on $(0,\frac\pi2)$ and negative on $(\frac\pi2,\frac{3\pi}4]$. So $G\ge0$ on $[-\frac\pi4,\frac\pi2]$, and there $G$ increases with $|u|$ on each side of $0$. On $[\frac\pi2,\frac{3\pi}4]$ we have $G\ge G(\frac{3\pi}4)=1+\sqrt2-\frac{3\pi}4>0.058>B$. Hence

$$
0\le\sum_iu_i\le2\delta^2,\qquad\sum_iG(u_i)\le2\delta^2,\qquad u_i<\tfrac\pi2 . \tag{8}
$$

*Lower bounds for $G$.* For $v\ge0$ we have $1-\cos v\ge\frac{v^2}2-\frac{v^4}{24}$ and $v-\frac{v^3}6\le\sin v\le v-\frac{v^3}6+\frac{v^5}{120}$. So

$$
G(-v)\ge\tfrac{v^2}2+\tfrac{v^3}6-\tfrac{v^4}{24}-\tfrac{v^5}{120}\ge\tfrac{v^2}2\quad(0\le v\le\tfrac\pi4),\qquad G(v)\ge\tfrac{v^2}2\Bigl(1-\tfrac v3-\tfrac{v^2}{12}\Bigr)\quad(v\ge0).
$$

By monotonicity, $|u|\ge\kappa\delta$ and $u<\frac\pi2$ imply $G(u)\ge\Pi(\kappa)\delta^2$ with

$$
\Pi(\kappa)=\frac{\kappa^2}2\Bigl(1-\frac{0.1419\,\kappa}3-\frac{(0.1419\,\kappa)^2}{12}\Bigr),
$$

$$
\Pi(1)>0.475,\quad\Pi(1.44)>0.96,\quad\Pi(1.54)>1.09,\quad\Pi(1.88)>1.59,\quad\Pi(2.07)>1.91 . \tag{9}
$$

*Normalised positions.* Let $v_i=u_i/u(e_2)$. Then $|v_i|=|u_i|/\delta$, and by (6) $v_i=\arctan(TX_i)/\arctan T$. By (8) $|\sum_iv_i|\le2\delta<0.284$. By Lemma 3 each $v_i$ is of one of four kinds.

- It is $g:=v(w)$. Here $0.1715<\omega^2\le g\le\omega^2T/\arctan T<0.172$, by concavity of $\arctan$ on $[0,\infty)$, by $\arctan v\le v$, and because $T/\arctan T$ increases with $T\le\omega^3$.
- It is at least $1$.
- It is $-1$, for the ray $e_1$.
- It is at most $-2.07$, because $\arctan(TX_0)/\arctan T\ge X_0\bigl(1-\frac{(TX_0)^2}3\bigr)>2.07$.

*Cases.*

- $m=4$: $\sum_iv_i=4g>0.68$, impossible.
- $m=3$: the fourth value is at least $1$ or at most $-1$. So $\sum_iv_i>1$ or $\sum_iv_i<0.516-1$, impossible.
- $m=2$: if the other two values have the same sign, then $\sum_iv_i>2$ or $\sum_iv_i<0.344-2$, impossible. So they are $y\ge1$ and $-x$ with $x\ge1$. If $x=1$, then $\sum_iv_i\ge2g>0.34$, impossible. So $x\ge2.07$ and $y\ge x-2g-0.284\ge1.44$. Then $\sum_iG(u_i)\ge(1.91+0.96)\delta^2>2\delta^2$, against (8).
- $m=1$, the other three of one sign: $\sum_iv_i>3$ or $\sum_iv_i<0.172-3$, impossible.
- $m=1$, two others at least $1$ and one equal to $-x$: then $x\ge2+g-0.284>1.88$, and $\sum_iG(u_i)\ge(1.59+2\cdot0.475)\delta^2>2\delta^2$, against (8).
- $m=1$, one other $y\ge1$ and two at most $-1$: then $y\ge2-g-0.284>1.54$, and $\sum_iG(u_i)\ge(1.09+2\cdot0.475)\delta^2=2.04\thinspace \delta^2>2\delta^2$, against (8).

This proves the claim. In the equality case $\sum_iu_i=0$, which means $\theta_{11}=\theta_{00}+\theta_{01}+\theta_{10}$, and all $\theta_i$ lie in $(0,\frac\pi2)$. By Section 4 the vectors lie in one plane.

### 5.5 Size of the gap and small caps

From $\sin u(e_1)=(\sin\theta-\cos\theta)/\sqrt2$ with $\theta=\theta(p,q)$ we get $\sin|u(e_1)|=\frac{|p^2-2pq-q^2|}{\sqrt2(p^2+q^2)}=\frac1{\sqrt2(p^2+q^2)}$. By (7) this says $P_{2k-1}=p^2+q^2=(1+r^2)p^2$. Since $(1+r)p=H_k\le M<H_{k+1}=(3+r)p$,

$$
\frac{29}{289}\le\frac{1+r^2}{(3+r)^2}<\frac{P_{2k-1}}{M^2}\le\frac{1+r^2}{(1+r)^2}\le\frac{29}{49},
$$

because on $[\frac25,\frac12]$ the left fraction increases with $r$ and the right one decreases. With $8-(S^\ast)^2=4/P_{2k-1}^2$ this is the third item of Theorem 1.

*$M=1$.* The cosines are $0$ or $\pm1$, so $S$ is an integer. Here $G\ge0$ on $[-\frac\pi4,\frac{3\pi}4]$ gives $\mathcal C\ge0$ and $S\le2\sqrt2$, so $S\le2$. Equal vectors attain $2$.

*$M=2$.* The angles are $0,\alpha,\frac\pi2,\pi-\alpha,\pi$ with $\cos\alpha=\frac35$ and $\frac\pi4<\alpha<\frac\pi3$. If no $\theta_i$ is $0$, then $S\le\frac{12}5$. If exactly one is $0$, then $3\alpha<\pi$ forces another to be at least $\frac\pi2$, and $S\le1+0+\frac65$. If two are $0$, the other two have sum at least $\pi$, their cosines have sum at most $0$, and $S\le2$. If three are $0$, the fourth is $\pi$ and $S=2$. The value $\frac{12}5$ is attained by $a_0=(1,0,0)$, $a_1=(0,1,0)$, $b_0=\frac15(3,3,\sqrt7)$, $b_1=\frac15(3,-3,\sqrt7)$. ∎

In the plane the maximum for $M=2$ is only $2$. The book proves this in Appendix G.10, and the program confirms it by listing all planar configurations.

## 6. Proof of Theorem 2

Write $\cos\theta=a/c$ and $\sin\theta=b/c$ with $b\ge0$, $c\ge1$ and $\gcd(a,b,c)=1$. Then $a^2+b^2=c^2$, and $c$ is the least common denominator. The cap $c\le C$ is invariant under $\theta\mapsto\pi-\theta$. So Section 4 applies, with four angles of this kind in place of $\mathcal R_M$.

**Lemma 4.** Let $C\ge5$ and $P_{2k-1}\le C<P_{2k+1}$, and let $\delta$ be as in Section 5 for this $k$. Every angle $\theta$ as above with $c\le C$ satisfies $|\theta-\frac\pi4|\ge\delta$, with equality only for the angles of $e_1$ and $e_2$.

*Proof.* Let $u=\theta-\frac\pi4$ and suppose $|u|\le\delta<\frac\pi4$. Then $0<\theta<\frac\pi2$ and $a,b\ge1$. Put $D=|a-b|$ and $E=a+b$. In a primitive triple exactly one of $a,b$ is even, so $D$ is odd. We have $E^2-2c^2=-D^2$ and $\sin|u|=\frac D{\sqrt2\thinspace c}\le\sin\delta=\frac1{\sqrt2\thinspace P_{2k-1}}$. Hence

$$
D\,P_{2k-1}\le c\le C<P_{2k+1}=6P_{2k-1}-P_{2k-3}<6P_{2k-1},
$$

and $D\in\lbrace1,3,5\rbrace$. Suppose $D=3$ or $D=5$. Then $E^2\equiv2c^2$ modulo the prime $D$. Since $2$ is not a square modulo $3$ or $5$, both $c$ and $E$ are divisible by $D$. So $D$ divides $E\pm(a-b)$, that is $2a$ and $2b$, and hence $a$, $b$ and $c$, a contradiction. So $D=1$ and $E^2-2c^2=-1$. The positive solutions of this equation are given by $E+c\sqrt2=(1+\sqrt2)^j$ with $j$ odd, so $c=P_j$ with $j$ odd and $P_{2k-1}\le P_j<P_{2k+1}$. Therefore $c=P_{2k-1}$ and $|u|=\delta$. The angles $\frac\pi4\pm\delta$ are those of $e_1$ and $e_2$. ∎

The ray $e_1$ satisfies the cap, because the denominator of its cosine and sine divides $p^2+q^2=P_{2k-1}\le C$. The angle of $e_2$ is $\frac\pi2$ minus the angle of $e_1$, so $e_2$ satisfies it too. The argument of Section 5.3 used only $|u_i|\ge\delta$ and $\sum_iu_i\ge0$. It gives the bound and the equality cases. For $C\le4$ only $c=1$ is possible, since the smallest hypotenuse of a triple with $a,b\ne0$ is $5$. The angles are then those of $\mathcal R_1$, and Section 5.5 gives the maximum $2$. ∎

The proof explains why the two caps give the same staircase. Under both caps the best four angles are $\frac\pi4\pm\delta$, each used twice, and nothing closer to $\frac\pi4$ can be used with profit. Under the cap on denominators nothing closer exists at all. Under the cap on heights the ray $w$ may be closer, but it has no partner on the other side to balance it.

## 7. Quadratic targets: preparations

Let $\theta_0,\tau,N$ be as in Theorem 4. Put $D=\tau'-\tau\ne0$ and $\mathfrak L=\mathbb Z+\mathbb Z\tau$. Let $Q_0\ge1$ be an integer for which $Q_0\tau$ is an algebraic integer, and let $\mathcal N$ be the norm of $K$. Condition (3) holds for $\theta_0\le\frac\pi4$, since the difference of the two sides has the derivative $-(\pi-\theta_0)\cos\theta_0<0$ and the value $1+\frac1{\sqrt2}-\frac{3\pi}{4\sqrt2}>0.04$ at $\frac\pi4$. Because $\theta_0<\frac\pi2$ we have $0<\tau<1$.

### 7.1 Coordinates

Let $z=(s,t)$ be a ray, $\alpha=\alpha(z)$, $\rho=\rho(z)$ and $u=\theta(z)-\theta_0$. From $s=(\alpha-\alpha')/D$ and $t=(\tau'\alpha-\tau\alpha')/D$ we get

$$
\tan\frac u2=\frac{t-s\tau}{s+t\tau}=\frac{D\alpha}{(1+\tau\tau')\alpha-(1+\tau^2)\alpha'}=\frac{a\rho}{1-b\rho},\qquad a=\frac{-D}{1+\tau^2},\quad b=\frac{1+\tau\tau'}{1+\tau^2} . \tag{10}
$$

So $u=u(\rho)$ is an analytic function near $\rho=0$, with

$$
u(\rho)=2a\rho+2ab\rho^2+O(\rho^3) . \tag{11}
$$

The sign of $ab$ is opposite to the sign of $D(1+\tau\tau')$. Thus case (a) of Theorem 4 is $ab\ge0$ and case (b) is $ab<0$. Note that $\rho\rho'=1$. Two rays with the same $\rho$ coincide, because then $\alpha_1/\alpha_2=\alpha_1'/\alpha_2'$ is rational.

### 7.2 The deficit

We have $\cos\theta_0-\cos(\theta_0+u)=\sin\theta_0\thinspace u+g(u)$ with

$$
g(u)=\cos\theta_0(1-\cos u)-\sin\theta_0(u-\sin u).
$$

So the *deficit* of a choice of $N$ rays is

$$
V:=N\cos\theta_0-\sum_i\cos\theta_i=\sin\theta_0\sum_iu_i+\sum_ig(u_i) . \tag{12}
$$

The derivative is $g'(u)=2\sin\frac u2\cos(\theta_0+\frac u2)$. It is negative on $[-\theta_0,0)$, positive on $(0,\pi-2\theta_0)$ and negative on $(\pi-2\theta_0,\pi-\theta_0)$. At the right end $g(\pi-\theta_0)=1+\cos\theta_0-(\pi-\theta_0)\sin\theta_0>0$ by (3). So $g>0$ except at $0$. Since $g(u)/u^2\to\frac12\cos\theta_0>0$ for $u\to0$, compactness gives

$$
c\,u^2\le g(u)\le C\,u^2\qquad\text{on }[-\theta_0,\pi-\theta_0] . \tag{13}
$$

For an admissible choice $\sum_iu_i\ge0$, so both terms of (12) are nonnegative. In particular $\sum_iu_i\le CV$ and $|u_i|\le C\sqrt V$.

### 7.3 Size of $\rho$

For a ray of height at most $M$ we have $|\alpha'|\le(1+|\tau'|)M$. The number $\mathcal N(Q_0\alpha)=Q_0^2\alpha\alpha'$ is a nonzero integer. Hence

$$
|\rho|=\frac{|\mathcal N(Q_0\alpha)|}{Q_0^2\alpha'^2}\ge\frac c{M^2},\qquad|\mathcal N(Q_0\alpha)|\le CM^2|\rho| . \tag{14}
$$

Fix a small $r_0>0$. For $|\rho|\le r_0$ the expansion (11) gives $c|\rho|\le|u|\le C|\rho|$. For $|\rho|>r_0$ we have $|\tan\frac u2|=|a|/|\rho^{-1}-b|\ge c$, so $|u|\ge c$. If $r_0$ is small enough, a ray with $|\rho|\le r_0$ has $t/s$ close to $\tau\in(0,1)$. Its height is then $s=|\alpha-\alpha'|/|D|$, which lies between $c|\alpha'|$ and $C|\alpha'|$.

Call an element $m+n\tau$ of $\mathfrak L$ *primitive* if $\gcd(m,n)=1$. If $\alpha\in\mathfrak L$ is primitive and $|\alpha/\alpha'|\le r_0$, then $\alpha$ or $-\alpha$ is $\alpha(z)$ for a ray $z$. For $s=(\alpha-\alpha')/D$ and $t=(\tau'\alpha-\tau\alpha')/D$ then have the same sign.

**Proof of the first statement of Theorem 4.** By (14) and the lines after it $|u_i|\ge cM^{-2}$ for every ray of height at most $M$. So $V\ge\sum_ig(u_i)\ge cM^{-4}$ for every admissible choice. ∎

### 7.4 Units and companions

There is an $\eta\in K$ with $\eta>1$, $\eta\eta'=1$ and $\eta\mathfrak L=\mathfrak L$. Choose an integer $f\ge1$ with $f\sqrt d\thinspace \mathfrak L\subset\mathfrak L$ and a solution $x,y\ge1$ of Pell's equation $x^2-f^2dy^2=1$, and put $\eta=x+yf\sqrt d$. Both $\eta$ and $\eta^{-1}=x-yf\sqrt d$ map $\mathfrak L$ into itself. Multiplication by $\eta$ is an automorphism of the group $\mathfrak L$, so it preserves primitivity. With $\rho(\alpha):=\alpha/\alpha'$ we have $\rho(\eta^{-k}\alpha)=\eta^{-2k}\rho(\alpha)$.

For a primitive $\alpha$ write $f\sqrt d\thinspace \alpha=G\alpha^\ast$ with $\alpha^\ast$ primitive and an integer $G\ge1$. Then $\rho(\alpha^\ast)=-\rho(\alpha)$ and $|\alpha^{\ast\prime}|\le f\sqrt d\thinspace |\alpha'|$. Also $\alpha^{\ast\ast}=\pm\alpha$ and $(\eta\alpha)^\ast=\pm\eta\alpha^\ast$. If $z$ is a ray with $|\rho(z)|\le r_0$, the companion $z^\ast$ of Section 2 exists and belongs to $\pm\alpha(z)^\ast$.

By (10) $\tan\frac{u(\rho)}2+\tan\frac{u(-\rho)}2=\frac{2ab\rho^2}{1-b^2\rho^2}$. So for small $\rho\ne0$

$$
u(z)+u(z^\ast)=u(\rho)+u(-\rho)\ \text{ has the sign of } ab,\text{ and is }0\text{ if } ab=0 . \tag{15}
$$

This is where the two cases separate. A ray and its companion cancel to first order. In case (a) such a pair is admissible, and in case (b) it is not.

*When is $ab=0$?* This means $\tau\tau'=-1$. If it holds, then $\tau^2-(\tau+\tau')\tau-1=0$ and $\tan\theta_0=\frac{2\tau}{1-\tau^2}=\frac{-2}{\tau+\tau'}$ is rational. The trace is not zero, since otherwise $\tau^2=1$. Conversely let $x=\tan\theta_0$ be rational. Then $\tau^2+\frac2x\tau-1=0$, so $\tau\tau'=-1$. In this case $u(z^\ast)=-u(z)$.

## 8. Proof of Theorem 4(a)

Here $ab\ge0$ and $N$ is even.

**Upper bound.** The element $1\in\mathfrak L$ is primitive. For large $k$ let $z_k$ be the ray of $\pm\eta^{-k}$. Then $\rho(z_k)=\eta^{-2k}$, and $z_k,z_k^\ast$ have heights at most $C\eta^k$. For $M\ge M_0$ take the largest $k$ with $C\eta^k\le M$ and use $\frac N2$ copies of $z_k$ and $\frac N2$ copies of $z_k^\ast$. By (15) the choice is admissible. The linear terms in (11) cancel, so $\sum_iu_i\le C\eta^{-4k}$, and by (12) and (13) $V\le C\eta^{-4k}\le CM^{-4}$. For $M<M_0$ it suffices to enlarge $C$, because the choice of $N$ right angles is always admissible.

**Finitely many optimal choices up to units.** Let $M\ge M_0$ and let $\alpha_1,\dots,\alpha_N$ belong to an optimal choice. Then $V\le CM^{-4}$, so $|u_i|\le CM^{-2}$ and $|\rho_i|\le CM^{-2}$. By (14) $|\mathcal N(Q_0\alpha_i)|\le C$ and $\alpha_i'^2\ge c/|\rho_i|\ge cM^2$. Let $\eta^k\le M<\eta^{k+1}$ and put $\beta_i=\eta^k\alpha_i\in\mathfrak L$. Then $|\beta_i'|=\eta^{-k}|\alpha_i'|\le C$ and $|\beta_i|=\eta^k|\rho_i\alpha_i'|\le C$. The image of $\mathfrak L$ under $\beta\mapsto(\beta,\beta')$ is discrete in $\mathbb R^2$. So all $\beta_i$ lie in a finite set $F\subset\mathfrak L$ that depends only on $\tau$ and $N$.

Put $r_i=\beta_i/\beta_i'$, so $\rho_i=\eta^{-2k}r_i$. By (11) and (12)

$$
0\le\sum_iu_i\le CM^{-4},\qquad\sum_iu_i=2a\eta^{-2k}\sum_ir_i+O(M^{-4}),
$$

so $|\sum_ir_i|\le CM^{-2}$. The sum $\sum_ir_i$ takes only finitely many values. For $M\ge M_0$ it is therefore zero:

$$
\sum_i\rho_i=0 . \tag{16}
$$

**Jumps.** Consider all multisets of $N$ primitive elements, up to signs, that satisfy (16) and that lie in $F$ after multiplication by a common power of $\eta$. Multiplication by $\eta$ divides them into finitely many orbits. Choose representatives $B_1,\dots,B_J$ and put $B_{j,k}=\eta^{-k}B_j$ and $x=\eta^{-k}$. For $B_j=\lbrace\beta_i\rbrace$ and $r_i=\beta_i/\beta_i'$ the following holds.

- The sum of the $u_i$ of $B_{j,k}$ is $\sum_iu(r_ix^2)$, an analytic function of $x$ near $0$. So on some interval $(0,x_0)$ it is either nonnegative throughout or negative throughout. Discard the orbits of the second kind. They are inadmissible for all large $k$.
- The deficit $V_j(x)$ is analytic near $0$. By (11), (12) and (16) $V_j(x)=v_jx^4+O(x^6)$ with $v_j=(2ab\sin\theta_0+2a^2\cos\theta_0)\sum_ir_i^2>0$.
- The height is $\mathcal H_j(x)=\max_i|x\beta_i-x^{-1}\beta_i'|/|D|$. The numbers $|x^2\beta_i-\beta_i'|$ are analytic near $0$, because $\beta_i'\ne0$. So on some interval $(0,x_0)$ the maximum is attained by one fixed index $i(j)$.

Let $k_0$ be so large that all $B_{j,k}$ with $k\ge k_0$ consist of rays with $|\rho|\le r_0$ and are admissible. For $M\ge M_0$ every optimal choice is one of them, because $|\rho_i|\le CM^{-2}$ forces $k$ to be large.

*Comparison.* Compare $B_{j,k}$ with $B_{l,k+e}$. As $k\to\infty$, the quotient of the deficits is $\frac{v_l}{v_j}\eta^{-4e}(1+o(1))$ and the quotient of the heights is $\mathrm{const}\cdot\eta^e(1+o(1))$, uniformly in $e\ge0$. So there is an $e_0$ such that for $e\ge e_0$ and all large $k$ the second choice has a smaller deficit and a larger height. For each of the finitely many triples $(j,l,e)$ with $|e|<e_0$, the functions $V_l(\eta^{-e}x)-V_j(x)$ and $x\bigl(\mathcal H_l(\eta^{-e}x)-\mathcal H_j(x)\bigr)$ are analytic near $0$. So each of them is positive, zero or negative on a whole interval $(0,x_0)$. Hence there is a $k_1$ such that, for $k,k+e\ge k_1$, the comparison of deficits and heights of $B_{j,k}$ and $B_{l,k+e}$ depends only on $(j,l,e)$.

Call $B_{j,k}$ a *strict record* if no $B_{l,k'}$ of smaller or equal height has a smaller deficit and none of smaller height has the same deficit. The finitely many $B_{l,k'}$ with $k_0\le k'<k_1$ have a larger deficit than $B_{j,k}$ once $k$ is large. So for large $k$ it depends only on $j$ whether $B_{j,k}$ is a strict record. Let $J^\ast$ be the set of the $j$ for which it is.

*For large $M$ the cap $M$ is a jump if and only if $M$ is the height of a strict record.* Let $M$ be a jump and let $B_{j,k}$ be optimal at $M$. Its height is $M$, since otherwise it would have been available at $M-1$. No choice of height at most $M$ has a smaller deficit. No choice of smaller height has the same deficit, since $M$ is a jump. So $B_{j,k}$ is a strict record. Conversely let $B_{j,k}$ be a strict record of height $M$. The optimum at $M$ is some $B_{l,k'}$, so $B_{j,k}$ is optimal at $M$, and the optimum at $M-1$ is worse by the definition of a strict record.

So, up to finitely many exceptions, the jumps are the numbers

$$
h_{j,k}=\frac{|\eta^{-k}\beta-\eta^k\beta'|}{|D|},\qquad j\in J^\ast,\ \beta=\beta_{i(j)} .
$$

For large $k$ the expression between the bars has a constant sign, and therefore $h_{j,k+1}+h_{j,k-1}=(\eta+\eta^{-1})h_{j,k}$.

**Four angles.** Let $N=4$ and let (16) hold, so $\rho_1+\rho_2=-(\rho_3+\rho_4)=:\Sigma$ with $\rho_i\rho_i'=1$. If $\Sigma=0$, then $\rho_2=-\rho_1$ and $\rho_4=-\rho_3$. If $\Sigma\ne0$, conjugation gives $\Sigma'=\frac{\Sigma}{\rho_1\rho_2}$ and $\Sigma'=\frac{\Sigma}{\rho_3\rho_4}$, so $\rho_1\rho_2=\rho_3\rho_4$. Then the pairs $\lbrace\rho_1,\rho_2\rbrace$ and $\lbrace-\rho_3,-\rho_4\rbrace$ have the same sum and the same product, so they are equal. A ray is determined by its $\rho$, and $\rho(z^\ast)=-\rho(z)$. So in all cases the four rays are $y,y^\ast,z,z^\ast$ for two rays $y,z$. By (11), (12) and (16)

$$
V=2v_0\bigl(\rho(y)^2+\rho(z)^2\bigr)+O(M^{-6}),\qquad v_0=2ab\sin\theta_0+2a^2\cos\theta_0>0 .
$$

Let $\rho_{\min}$ be the least $|\rho(z)|$ over all rays $z$ for which $z$ and $z^\ast$ have height at most $M$. The rays $z_k$ show $\rho_{\min}\le CM^{-2}$, so $\eta^{2k}\rho_{\min}$ also lies in a finite set. Suppose that $|\rho(y)|$ or $|\rho(z)|$ is larger than $\rho_{\min}$. Then $\rho(y)^2+\rho(z)^2-2\rho_{\min}^2$ is $\eta^{-4k}$ times a positive number from a finite set, so it is at least $cM^{-4}$. For $M\ge M_0$ this exceeds the error term. So the choice is worse than $(z,z,z^\ast,z^\ast)$ with $|\rho(z)|=\rho_{\min}$, which is admissible by (15). Since $|\rho(z)|$ determines the pair $\lbrace z,z^\ast\rbrace$, the optimum is unique up to order. If $ab=0$, then $u(z^\ast)=-u(z)$ and the maximum is

$$
2\cos(\theta_0+u)+2\cos(\theta_0-u)=4\cos\theta_0\cos u,\qquad u=\theta(z)-\theta_0 .
$$

Together with Section 7.4 this proves part (a). ∎

## 9. Proof of Theorem 4(b)

Here $ab<0$.

**Lower bound, $N\ge2$.** Consider an admissible choice of height at most $M$ with deficit $V$. If some $|\rho_i|>r_0$, then $V\ge c$. Otherwise, if $r_0$ is small, $|u(\rho)-2a\rho-2ab\rho^2|\le|ab|\rho^2$ for $|\rho|\le r_0$. With $\sum_iu_i\ge0$ this gives

$$
2a\sum_i\rho_i\ \ge\ 2|ab|\sum_i\rho_i^2-|ab|\sum_i\rho_i^2=|ab|\sum_i\rho_i^2>0 . \tag{17}
$$

So here an exact cancellation $\sum_i\rho_i=0$ is impossible. This is the whole difference from case (a).

Let $\Sigma=\sum_i\rho_i\ne0$, $N_i=\mathcal N(Q_0\alpha_i)$ and $Q=\prod_i|N_i|$. Since $\rho_i=(Q_0\alpha_i)^2/N_i$, the number $Q\Sigma$ is a nonzero algebraic integer in $K$. Hence $|Q\Sigma|\cdot|Q\Sigma'|\ge1$. By (14) $|\Sigma'|=|\sum_i\rho_i^{-1}|\le CM^2$. Therefore

$$
|\Sigma|\ge\frac c{Q^2M^2} . \tag{18}
$$

On the other side, (11) and (13) give $2|a\Sigma|\le\sum_iu_i+C\sum_i\rho_i^2\le CV$. Let $L=M^2\max_i|\rho_i|\ge c$. By (14) $Q\le CL^N$. So

$$
V\ge c\max_i\rho_i^2=cL^2M^{-4},\qquad V\ge c|\Sigma|\ge cL^{-2N}M^{-2} .
$$

Multiply the $N$-th power of the first inequality by the second. The powers of $L$ cancel and $V^{N+1}\ge cM^{-4N-2}$, that is, $V\ge cM^{-4+2/(N+1)}$.

**Upper bound, $N\ge4$ even.** The idea is to find four rays whose $\rho$ almost cancel and leave a small rest of the right sign, just enough to pay for the quadratic term in (17).

*Step 1: many rays.* For $n\ge1$ let $m_n$ be the integer with $\beta_n':=m_n+n\tau'\in[1,2)$. Put $\beta_n=m_n+n\tau=\beta_n'-nD\in\mathfrak L$. For $n\ge n_0:=\lceil4/|D|\rceil$ we have $\frac12|D|n\le|\beta_n|\le Cn$, and $\beta_n$ has the sign of $-D$. So the numbers $r_n:=\beta_n/\beta_n'$ all have the same sign, and $cn\le|r_n|\le Cn$. We claim that for $X\ge X_0$ at least $X/2$ of the $n\in[n_0,X]$ satisfy $\gcd(m_n,n)=1$.

If a prime $p$ divides both numbers, then $n=p\nu$, $m_n=p\mu$, $\mu+\nu\tau'\in[\frac1p,\frac2p)$ and $\nu\le X/p$. For a fixed $p$ the number of such $\nu$ is $X/p^2+o(X)$, because the multiples of $\tau'$ are equidistributed modulo $1$. For a bound that is uniform in $p$, note that for integers $\nu\ge1$ and $\mu$ with $|\mu+\nu\tau'|\le1$ we have $|\mu+\nu\tau'|\ge c/\nu$. For the norm of $Q_0(\mu+\nu\tau)$ is a nonzero integer and $|\mu+\nu\tau|\le C\nu$. It follows that such $\nu\le X/p$ exist only if $\frac2p\ge\frac{cp}X$, that is $p\le C\sqrt X$. It also follows that the values $\mu+\nu\tau'$ of two different $\nu\le X/p$ differ by at least $cp/X$. Since they lie in an interval of length $\frac1p$, there are at most $1+\frac X{cp^2}$ of them. Summing over the primes $p$ with $Y<p\le C\sqrt X$ gives at most $C\sqrt X+\frac{CX}Y$. The primes $p\le Y$ contribute at most $X\sum_pp^{-2}+o(X)$, and

$$
\sum_p\frac1{p^2}<\frac14+\sum_{n\ge3\text{ odd}}\frac1{n^2}=\frac14+\frac{\pi^2}8-1<0.484 .
$$

Choose $Y$ large and then $X$ large. Then fewer than $\frac X2-n_0$ of the integers $n\le X$ have $\gcd(m_n,n)>1$, which proves the claim. The elements $\beta_n$ with $\gcd(m_n,n)=1$ are primitive. They are different up to sign, because $\beta_n'>0$, so their $r_n$ are different.

*Step 2: pigeonhole.* These $r_n$ form at least $X^2/8$ unordered pairs, repetition allowed, and the sums $|r_{n_1}|+|r_{n_2}|$ lie in $(0,CX]$. So two different pairs satisfy

$$
e:=|r_{n_1}+r_{n_2}-r_{n_3}-r_{n_4}|\le\frac CX .
$$

Here $e\ne0$. For if $r_{n_1}+r_{n_2}=r_{n_3}+r_{n_4}$, which is not $0$ because all signs agree, then conjugation and $rr'=1$ give $r_{n_1}r_{n_2}=r_{n_3}r_{n_4}$, and the pairs coincide. As in the proof of (18), with $Q=\prod_{j\le4}|\mathcal N(Q_0\beta_{n_j})|\le CX^4$ and $|\sum_j\pm r_{n_j}^{-1}|\le C$, we get $e\ge cX^{-8}$.

*Step 3: the choice of rays.* Let $y_j$ be the ray of $\pm\eta^{-k}\beta_{n_j}$. Then $\rho(y_j)=\eta^{-2k}r_{n_j}$, and as long as these numbers are small, $y_j$ and $y_j^\ast$ have height at most $C\eta^k$. Take the largest $k$ with $C\eta^k\le M$. The two choices $y_1,y_2,y_3^\ast,y_4^\ast$ and $y_1^\ast,y_2^\ast,y_3,y_4$ have opposite sums $\sum_i\rho_i=\pm\eta^{-2k}(r_{n_1}+r_{n_2}-r_{n_3}-r_{n_4})$. Take the one with $a\sum_i\rho_i=|a|\eta^{-2k}e>0$, and add $\frac{N-4}2$ pairs $y_1,y_1^\ast$. Then

$$
\sum_iu_i\ge2|a|\eta^{-2k}e-C\sum_i\rho_i^2\ge cX^{-8}M^{-2}-CX^2M^{-4}\ge0
$$

if $X=\lfloor c_1M^{1/5}\rfloor$ with a small constant $c_1$. For this $X$ all $|\rho_i|\le CXM^{-2}$ tend to $0$, so the expansions are justified for $M\ge M_0$. The choice is admissible, and by (12) and (13)

$$
V\le C\Bigl(\eta^{-2k}e+\sum_i\rho_i^2\Bigr)\le C\bigl(X^{-1}M^{-2}+X^2M^{-4}\bigr)\le CM^{-11/5} .
$$

For $M<M_0$ enlarge $C$ as before.

**Large norms.** Let $N\ge4$ be even and take an optimal choice at $M\ge M_0$. By the upper bound $V\le CM^{-11/5}$, so all $|\rho_i|\le r_0$ and (18) applies. Hence $cQ^{-2}M^{-2}\le|\Sigma|\le CV\le CM^{-11/5}$. So $Q\ge cM^{1/10}$, and some $|\mathcal N(Q_0\alpha_i)|=Q_0^2|\alpha_i\alpha_i'|$ is at least $cM^{1/(10N)}$. ∎

## 10. Proof of Theorem 3

**Part 1.** Let $x=\tan\frac\pi{4n}$ and $\zeta=e^{\mathrm i\pi/(2n)}$, a primitive $4n$-th root of unity. Then $x=-\mathrm i\frac{\zeta-1}{\zeta+1}$, $\zeta=\frac{1+\mathrm ix}{1-\mathrm ix}$ and $\mathrm i=\zeta^n$, so $\mathbb Q(x,\mathrm i)=\mathbb Q(\zeta)$. Since $x$ is real, $[\mathbb Q(\zeta):\mathbb Q(x)]=2$. So $x$ has degree $\varphi(4n)/2=\varphi(2n)$, where $\varphi$ is Euler's function. This is $2$ if and only if $2n\in\lbrace3,4,6\rbrace$, that is $n\in\lbrace2,3\rbrace$.

**Reduction to Theorem 4.** Let $\ell_1,\dots,\ell_{2n-1}$ be the angles between consecutive vectors of the chain $a_1,b_1,a_2,b_2,\dots,a_n,b_n$, and let $L=\angle(a_1,b_n)$. Put $\theta_i=\ell_i$ for $i<2n$ and $\theta_{2n}=\pi-L$. Then $S_n=\sum_{i=1}^{2n}\cos\theta_i$, and Lemma 1 gives $\sum_i\theta_i\ge\pi$. So $S_n^\ast(M)\le N\cos\theta_0-\Delta(M)$ with $N=2n$ and $\theta_0=\frac\pi{2n}$. Conversely, by Lemma 2 a choice of angles with

$$
\sum_{i\le2n}\theta_i\ge\pi,\qquad\sum_{i<2n}\theta_i\le\pi,\qquad\theta_i+\theta_{2n}\le\pi\quad(i<2n) \tag{19}
$$

is realised by unit vectors in $\mathbb R^3$. The last two conditions hold if all $\theta_i$ are close to $\frac\pi{2n}$. This is the case for all optimal choices in (2) at large $M$, by (13) and because $\Delta(M)\to0$, which for $n\le3$ follows from Theorem 4. So for $M\ge M_0$ the two maxima are equal and have the same optimal choices.

**Parts 3 and 4.** For $n=3$ we have $\tau=2-\sqrt3$, $\tau'=2+\sqrt3$ and $(\tau'-\tau)(1+\tau\tau')=4\sqrt3>0$. This is case (b) with $N=6$. The exponent of the lower bound is $-4+\frac27=-\frac{26}7$. The norm form is $(t-s\tau)(t-s\tau')=t^2-4st+s^2$, and $\frac1{10N}=\frac1{60}$. The norm form is symmetric in $s$ and $t$, so it does not matter that the closing pair enters through its supplement.

Convergents and intermediate convergents of a quadratic irrational have bounded norm forms. Let $t=h_{j-1}+ih_j$ and $s=k_{j-1}+ik_j$ with $0\le i\le c_{j+1}$. The errors $h_{j-1}-k_{j-1}\tau$ and $h_j-k_j\tau$ have opposite signs, so $|t-s\tau|\le|h_{j-1}-k_{j-1}\tau|<\frac1{k_j}$, while $s\le(c_{j+1}+1)k_j$. The partial quotients $c_j$ are bounded, so $|t-s\tau|\cdot|t-s\tau'|\le C$. For large $M$ an optimal configuration therefore contains a ray of neither kind. For CHSH the statement about $M^4(2\sqrt2-S^\ast)$ follows from $2\sqrt2-S^\ast=\frac{8-(S^\ast)^2}{2\sqrt2+S^\ast}$ and Theorem 1.

**Part 2, a chord.** Angles are in degrees here. Let

$$
A=\theta(4,1)=28.0724\ldots,\quad B=\theta(3,1)=36.8698\ldots,\qquad\cos A=\tfrac{15}{17},\quad\cos B=\tfrac45 .
$$

Let $\mu=\frac{7/85}{B-A}=0.00936\ldots$ per degree, and let $\varepsilon(\theta)=\frac{15}{17}-\mu(\theta-A)-\cos\theta$ be the height of the chord through $(A,\cos A)$ and $(B,\cos B)$ above the cosine. For six angles

$$
\sum_i\cos\theta_i=6\cdot\tfrac{15}{17}-\mu(180-6A)-\Lambda,\qquad\Lambda:=\mu\Bigl(\sum_i\theta_i-180\Bigr)+\sum_i\varepsilon(\theta_i) .
$$

So we have to minimise the *loss* $\Lambda$ over all choices with $\sum_i\theta_i\ge180$. No fraction with denominator at most $5$ lies strictly between $\frac14$ and $\frac13$. The cosine is concave on $[0,90]$, so for rays of height at most $5$ and $\theta\le90$ we have $\varepsilon\ge0$, with equality only at $A$ and $B$. The values are, rounded down:

| $t/s$ | $0$ | $\frac15$ | $\frac14$ | $\frac13$ | $\frac25$ | $\frac12$ | $\frac35$ | $\frac23$ | $\frac34$ | $\frac45$ | $1$ | larger |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $\varepsilon$ | 0.145 | 0.0103 | 0 | 0 | 0.0128 | 0.047 | 0.0948 | 0.129 | 0.174 | 0.2018 | 0.302 | above 0.40 |

*$M=4$.* The choice $A^4B^2$ has angle sum $186.03$ and loss $\Lambda<0.0565$. Consider another choice that is at least as good. By the table it uses only $A$, $B$ and at most one ray $(2,1)$, whose angle is $53.13$.

- With one ray $(2,1)$ the sum is at least $53.13+5A>193.4$, and $\Lambda>0.12$.
- Otherwise it is $A^{6-j}B^j$. For $j\le1$ the sum is at most $5A+B<177.3$, which is not admissible. For $j\ge3$ the sum is at least $3A+3B>194.8$, and $\Lambda>0.13$.

So $A^4B^2$ is the only optimal choice, with the value $4\cdot\frac{15}{17}+2\cdot\frac45=\frac{436}{85}$. With $\theta_6=B$ the conditions (19) hold: $\sum_{i<6}\theta_i=149.15\ldots$ and $\theta_i+\theta_6\le2B<180$. So $S_3^\ast(4)=\frac{436}{85}$.

*$M=5$.* Let $E=\theta(5,1)=22.61\ldots$ and $E_2=\theta(5,2)=43.60\ldots$ The choice $A^3B^2E$ is admissible. Its angle sum is $180.57\ldots$, and exactly, $(4+\mathrm i)^3(3+\mathrm i)^2(5+\mathrm i)=-18+3574\thinspace \mathrm i$ has argument slightly above $90$. Its loss is $\Lambda<0.0055+0.0104=0.0159$. Consider a choice that is at least as good. It uses only $A,B,E,E_2$, since every other ray costs at least $0.047$. It uses at most one of $E$ and $E_2$, since two of these rays cost at least $0.0206$.

- With neither, it is $A^{6-j}B^j$, and $\Lambda>0.056$ by the case $M=4$.
- With $E$ it is $A^{5-j}B^jE$. For $j\le1$ the sum is at most $4A+B+E<171.8$, which is not admissible. For $j\ge3$ the sum is at least $2A+3B+E>189.3$, and $\Lambda>0.087$. So $j=2$.
- With $E_2$ the sum is at least $5A+E_2>183.9$, and $\Lambda>0.036+0.0128>0.0159$.

So $A^3B^2E$ is the only optimal choice, with the value $3\cdot\frac{15}{17}+2\cdot\frac45+\frac{12}{13}=\frac{5713}{1105}$. With $\theta_6=B$ we have $\sum_{i<6}\theta_i=143.70\ldots$ and $180-B=143.13\ldots$, so (19) holds and $S_3^\ast(5)=\frac{5713}{1105}>\frac{5668}{1105}=\frac{436}{85}$.

The convergents of $2-\sqrt3$ are $\frac01,\frac13,\frac14,\frac3{11},\frac4{15},\frac{11}{41},\frac{15}{56},\dots$, and the intermediate ones with denominator at least $3$ are $\frac27,\frac7{26},\frac{26}{97},\dots$ None has the denominator $5$. ∎

In terms of $I_3=3-\frac12S_3$ the least values are $\frac{37}{85}\approx0.4353$ for $M=4$ and $\frac{917}{2210}\approx0.4149$ for $M=5$. The quantum value is $3-\frac32\sqrt3\approx0.4019$.

## 11. Computed staircases

The numbers in this section come from complete exact searches (Section 14). They illustrate the theorems and are not used in the proofs.

**Three settings per side.** The first values are

| $M$ | optimal choice of six rays | $S_3^\ast(M)$ | least $I_3$ |
| ---: | --- | --- | ---: |
| 3 | $(1,0),(3,1)^5$ | $5$ | 0.50000 |
| 4 | $(3,1)^2,(4,1)^4$ | $436/85$ | 0.43529 |
| 5 | $(3,1)^2,(4,1)^3,(5,1)$ | $5713/1105$ | 0.41493 |
| 7 | $(3,1),(4,1)^4,(7,2)$ | $23329/4505$ | 0.41077 |
| 9 | $(4,1),(7,2)^4,(9,2)$ | $23356/4505$ | 0.40777 |
| 11 | $(4,1)^3,(7,2),(10,3),(11,3)$ | $33146869/6383585$ | 0.40374 |
| 15 | $(4,1),(7,2),(11,3),(15,4)^3$ | $73317551/14114165$ | 0.40270 |

For $M=1$ and $M=2$ the maxima are $4$ and $\frac{22}5$. The jumps from $M=3$ to $M=1500$ are

$$
\begin{aligned}
&3,4,5,7,9,11,15,19,23,26,34,37,41,48,49,67,71,86,89,100,101,115,116,131,138,153,\\
&179,183,220,235,250,265,321,362,515,668,780,933,1295,1310 .
\end{aligned}
$$

Only $3,4,7,11,15,26,41,153,362,780$ are heights of convergents or intermediate convergents of $2-\sqrt3$. At the heights $56,97,209,571,1351$ of such fractions nothing happens. An optimal choice made only of convergents and intermediate convergents occurs for $M=3,4,7,8,15,16,17,18$ and for no other $M$ between $3$ and $1500$. For $3\le M\le1500$ the optimal choice is unique and satisfies (19) with its largest angle as $\theta_6$. So it gives $S_3^\ast(M)$ and not only the maximum in (2).

**Four angles.** The table lists targets in case (a) with $N=4$, and the caps for which a complete search confirmed that $(z,z,z^\ast,z^\ast)$ is the only optimum.

| $\tau$ | $\theta_0$ | $ab$ | formula confirmed for |
| --- | ---: | --- | --- |
| $\sqrt2-1$ | $45^\circ$ | $0$ | $3\le M\le60000$, all $M\ge3$ by Theorem 1 |
| $\sqrt5-2$ | $\arctan\frac12=26.57^\circ$ | $0$ | $38\le M\le60000$ |
| $(\sqrt{13}-3)/2$ | $\arctan\frac23=33.69^\circ$ | $0$ | $274\le M\le20000$ |
| $(\sqrt3-1)/2$ | $40.21^\circ$ | $>0$ | $14\le M\le60000$ |
| $(\sqrt6-2)/2$ | $25.33^\circ$ | $>0$ | $17\le M\le20000$ |
| $(5+\sqrt5)/20$ | $39.78^\circ$ | $>0$ | $340\le M\le20000$ |
| $(\sqrt7-1)/5$ | $36.44^\circ$ | $>0$ | $1355\le M\le10040$ and $10120\le M\le20000$ |

In each row the cap just below the range is an exception. For $\tau=\sqrt5-2$ the jumps are

$$
2,3,4,5,9,21,29,33,38,123,161,521,682,2207,2889,9349,12238,39603,51841,\dots
$$

Without $33$ and the terms before $29$ these are four sequences with $h_{k+1}=18h_k-h_{k-1}$, which start with $29,521$ and $38,682$ and $123,2207$ and $161,2889$. The heights $17,72,305,\dots$ of the convergents of $\sqrt5-2=[0;4,4,4,\dots]$ do not occur. But $38,161,682,2889$ are heights of intermediate convergents, for example of $\frac9{38}$ and $\frac{38}{161}$. For $\tau=(\sqrt3-1)/2$ the jumps from $14$ on are $14,19,52,71,194,265,724,989,\dots$, two sequences with $h_{k+1}=4h_k-h_{k-1}$.

**$M_0$ can be large.** For $\tau=(\sqrt7-1)/5$ and $10041\le M\le10119$ the optimum is

$$
(1753,577),\ (6693,2203),\ (9643,3174),\ (10041,3305) .
$$

Its numbers $\rho_i$ do not cancel. Their sum is about $-7.6\cdot10^{-6}/M^2$, close enough to $0$ for these caps. The deficit is about $8108/M^4$, against $17594/M^4$ for the choice of the theorem. This does not contradict Theorem 4. By (11) the sum of the four $u_i$ is $2a\sum_i\rho_i+2ab\sum_i\rho_i^2$ up to smaller terms. Here $a>0$ and $b>0$, so the first term is negative and the second is positive. For this choice the second still outweighs the first. When the choice is multiplied by $\eta^{-k}$ as in Section 8, the first term shrinks like $\eta^{-2k}$ and the second like $\eta^{-4k}$, so for larger $k$ the sum is negative and the choice is not admissible. The example shows that a formula which holds over a long range of caps can still fail at a larger one, and that the finite checks for one target say nothing about $M_0$ for another.

## 12. What remains open

1. *The exponent for $S_3$.* The gap lies between $cM^{-26/7}$ and $CM^{-11/5}$. The following count suggests the exponent $\frac{24}7$. About $L$ rays of height at most $M$ have $|\rho|\le L/M^2$, so there are about $L^N$ choices of $N$ of them. Their sums $\sum_i\rho_i$ spread over a range of length $L/M^2$, and (17) needs a value between $c$ and $C$ times $L^2/M^4$. If the sums behaved like random numbers, this would become possible at $L^{N+1}\approx M^2$ and give a deficit of about $M^{-4+4/(N+1)}$. For $20\le M\le1500$ the product of the deficit with $M^{24/7}$ stays between $14$ and $99$. This is a heuristic with some numerical support, not a result.
2. *Infinitely many jumps away from the continued fraction.* The jump at $M=5$ is proved, and the list up to $1500$ is computed. For large $M$ Theorem 3 says that optimal configurations need rays of growing norm. It does not say that infinitely many jumps of $S_3^\ast$ occur at heights that belong to no convergent or intermediate convergent.
3. *Other angles.* For $n\ge4$ the number $\tan\frac\pi{4n}$ has degree at least $4$, and Theorem 4 does not apply. This includes the case $n=18$ for which the book lists exact minima. Theorem 4 also assumes (3), and its upper bounds need an even number of angles, in case (b) at least four.
4. *Explicit constants.* The constants $c,C,M_0$ in Theorems 3 and 4 are not computed.

## 13. Literature and what is new

**Bell inequalities.** The CHSH inequality is due to J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, *Proposed experiment to test local hidden-variable theories*, Phys. Rev. Lett. 23 (1969), 880–884, [doi:10.1103/PhysRevLett.23.880](https://doi.org/10.1103/PhysRevLett.23.880). The quantum bound $2\sqrt2$ is due to B. S. Cirel'son, *Quantum generalizations of Bell's inequality*, Lett. Math. Phys. 4 (1980), 93–100, [doi:10.1007/BF00417500](https://doi.org/10.1007/BF00417500). The chained inequalities go back to P. M. Pearle, *Hidden-variable example based upon data rejection*, Phys. Rev. D 2 (1970), 1418–1425, [doi:10.1103/PhysRevD.2.1418](https://doi.org/10.1103/PhysRevD.2.1418), and to S. L. Braunstein and C. M. Caves, *Wringing out better Bell inequalities*, Ann. Phys. 202 (1990), 22–56, [doi:10.1016/0003-4916(90)90339-P](https://doi.org/10.1016/0003-4916%2890%2990339-P). Their quantum bound is in S. Wehner, *Tsirelson bounds for generalized Clauser-Horne-Shimony-Holt inequalities*, Phys. Rev. A 73 (2006), 022110, [doi:10.1103/PhysRevA.73.022110](https://doi.org/10.1103/PhysRevA.73.022110). In these papers the measurement angles are unrestricted.

**Rational points on the circle.** An angle with rational cosine and sine is a rational point of the unit circle, so Lemma 4 concerns the approximation of the point $(\frac1{\sqrt2},\frac1{\sqrt2})$ by such points. The analogue of the constant in Hurwitz's theorem was determined by H. G. Kopetzky, *Rationale Approximationen am Einheitskreis*, Monatsh. Math. 89 (1980), 293–300, [doi:10.1007/BF01659493](https://doi.org/10.1007/BF01659493). B. Cha and D. H. Kim, *Intrinsic Diophantine approximation on the unit circle and its Lagrange spectrum*, Ann. Inst. Fourier 73 (2023), 101–161, [doi:10.5802/aif.3522](https://doi.org/10.5802/aif.3522), [arXiv:1903.02882](https://arxiv.org/abs/1903.02882), study which points of the circle are hardest to approximate. Table 1 of that paper lists $(\frac1{\sqrt2},\frac1{\sqrt2})$ first, with the least possible constant $\sqrt2$. That constant describes the limit of large denominators. For this one point Lemma 4 gives the closest rational points under every cap. These papers approximate one point by one rational point. Here several approximations must balance each other.

**Sums of several approximations.** T. H. Chan and A. V. Kumchev, *Approximating reals by sums of rationals*, 2005, [arXiv:math/0503440](https://arxiv.org/abs/math/0503440), show that every real number is within a constant times $N^{-k}$ of a sum of $k$ fractions with denominators at most $N$. Their question concerns the error of the sum alone. In Theorem 4 the individual errors are charged as well, by the quadratic term in (13), and the balance of the two decides the exponent.

**Standard tools.** The proofs use the positive solutions of $x^2-2y^2=-1$ and the solubility of Pell's equation, the elementary theory of continued fractions, the degree of cyclotomic fields, and the equidistribution of the multiples of an irrational number modulo $1$, for which see H. Weyl, *Über die Gleichverteilung von Zahlen mod. Eins*, Math. Ann. 77 (1916), 313–352, [doi:10.1007/BF01475864](https://doi.org/10.1007/BF01475864). The bounds from norms of algebraic integers are in the style of Liouville. The algebraic degrees of the values of the trigonometric functions at rational multiples of $\pi$ are classical, see D. H. Lehmer, *A note on trigonometric algebraic numbers*, Amer. Math. Monthly 40 (1933), 165–166, [doi:10.2307/2301023](https://doi.org/10.2307/2301023), and I. Niven, *Irrational Numbers*, Carus Mathematical Monographs 11, 1956.

**The book.** Theorem 1 is stated in Section 39.12 of the book and proved in its Appendix G.10. The proof here uses the same inequality (4) and the same division into the cases of Sections 5.3 and 5.4. It replaces the estimates for the neighbouring rays by the exact positions (6), which do not depend on $k$, and becomes shorter. For the case of Theorem 2 in which all four angles come from one Pythagorean triple with two directions on the coordinate axes, there is a theorem verified by the Lean kernel, [`sharp_rational_chsh_cutoff`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/AURICOmega/RationalPreparation/RationalCHSHCutoff.lean#L408). Reading 1 of the book caps the denominators of the *directions* in a common frame. That is a different problem. Two directions of denominator $13$ can enclose an angle of denominator $169$, so there the score $\frac{478}{169}$ is already possible at $C=13$.

**New here**, as far as a short search shows, are Theorem 2 for four unrelated angles, Theorem 3 with its counterexample at $M=5$, and Theorem 4 with the criterion by the conjugate direction. No claim of priority is made. The theorems of this note are written proofs. They have not been checked by a proof assistant.

## 14. Finite checks

The program [height-capped-bell-angles.py](height-capped-bell-angles.py) uses only the Python standard library, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/height-capped-bell-angles.py
```

It prints one line per check and ends with `68 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time.

**How the searches work.** By (12) a ray with $g(u)$ larger than the deficit of a known admissible choice can never belong to an optimal choice, for this cap or a larger one. For fixed $s$ the function $g$ is monotone in $t$ on both sides of $s\tau$ as long as $t\le s$, and it has a positive lower bound for $t>s$. So the program finds all rays that can matter by moving away from $s\tau$ until $g$ is too large. It then compares all choices of $N$ of them. Angles are fixed-point integers with $160$ binary digits. Every comparison closer than $2^{-140}$ is decided exactly, in $\mathbb Z$ or in $\mathbb Z[\sqrt d]$, and the values of the maxima are exact fractions.

| Section | What is checked | Range |
| --- | --- | --- |
| A | Pell identities and the two rays $e_1,e_2$ | $k\le39$ |
| A | Lemma 3, in integers, on all $41541$ rays of height below $H_{k+1}$ | $2\le k\le6$ |
| A | the numerical constants of Sections 5.2 to 5.4 | all that are used |
| A | Theorem 1: value, unique optimal choice, gap; the caps at which the choice changes | every $3\le M\le60000$ |
| B | the maxima for $M=1$ and $M=2$; the planar maximum for $M=2$ | all choices |
| C | the least $\lvert a-b\rvert/c$; Theorem 2: value and unique optimal choice | every $5\le C\le60000$ |
| D | part 1 of Theorem 3 | $n\le2000$ |
| D | part 2 of Theorem 3: the table of $\varepsilon$, and all choices of six rays | $M=4$ and $M=5$ |
| D | staircase of $S_3^\ast$, comparison with the convergents, conditions (19), size of the deficit | every $M\le1500$ |
| E | formula (10), $\rho\rho'=1$, companions | rays of height at most $12$, eight targets |
| E | the sign in (15) | rays next to $s\tau$, $20\le s<400$, eight targets |
| E | $\rho_1+\rho_2=\rho_3+\rho_4$ only for equal or for companion pairs | rays of height at most $9$, eight targets |
| E | condition (3) and the angle $46.44^\circ$ | |
| F | the four-angle formula of Theorem 4(a), jumps and recurrences, the exception for $(\sqrt7-1)/5$ | table in Section 11 |
| G | the construction of Section 9 for $\tau=2-\sqrt3$, with exact test of admissibility | $X=20,40,80,160,320$ |

The eight targets are the seven of the table in Section 11 and $2-\sqrt3$. The checks of part 2 of Theorem 3 are complete for the two caps and confirm the proof by hand. All other checks cover finite ranges of statements that are proved for all $M$, or for all large $M$. The computed staircases of Section 11 are results of the searches only. The program cannot test the constants $c,C,M_0$ or the exponents in Theorems 3 and 4. These rest on the written proofs.
