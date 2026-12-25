# Tests that always accept one pure state: the forced acceptance and the number of copies

A test receives $K$ copies of an unknown state and must accept a given pure state $v$ with certainty. Then it accepts every other state $u$ with probability at least $\lvert\langle u,v\rangle\rvert^{2K}$, and the projector onto $v^{\otimes K}$ attains this value at every $u$ at once. So the acceptance profile $\cos^{2K}$ on a circle through $v$ is the least one possible, and the only free choice is $K$. This note proves the statement with all its equality cases, computes the number of copies needed for a given tolerance, also when the test may stop after a random number of copies, and extends it to mixed targets. It then turns to a second profile, the Fabry–Pérot curve $\sin^2\bigl(\frac\pi2\frac1{1+F\sin^2x}\bigr)$. No test on a fixed number of copies has this acceptance. A test with a random number of copies has it exactly, at a mean cost of at most $\frac{\pi^2}4F$ copies, and a mean cost of order $F$ is necessary. Finally, the number of copies after which $\cos^{2K}$ is nowhere larger than the Fabry–Pérot curve is determined. It grows like $0.70905\,F$ and equals 71 for $F=100$.

## 1. The question

[Section 38.9](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s17-divine-lila-and-awakening-props.md) of *Geometric Intuition for Quantum Computing* models a "permission lock". An observer is described by a unit vector at angle $\alpha$ in a real plane, and the lock is tuned to the angle $\theta^\ast=0.739085\ldots$, the solution of $\cos\theta=\theta$. The lock must open with certainty at $\alpha=\theta^\ast$ and should open rarely at other angles. The section offers two mechanisms.

- *Mechanism A* reads $K$ copies of the state and applies the projector onto $K$ copies of the target. It opens with probability $\cos^{2K}(\alpha-\theta^\ast)$, and the book takes $K=12$. This probability is the squared overlap of a rank-one measurement, an instance of the Lean theorem [`rank_one_born_pairing_weight`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Observer/Conditioning/RankOneBornPairingWeight.lean#L36).
- *Mechanism B* is a rotation by the angle $\frac\pi2g$ with the resonance factor $g=1/(1+F\sin^2(\alpha-\theta^\ast))$. It opens with probability $\sin^2(\frac\pi2g)$, and the book takes $F=100$.

The section compares the two numerically.

| angle $\alpha$ | mechanism A, $K=12$ | mechanism B, $F=100$ | smaller |
| ---: | ---: | ---: | --- |
| $0^\circ$ | 0.00070578 | 0.00114683 | A |
| $15^\circ$ | 0.05818178 | 0.00504246 | B |
| $60^\circ$ | 0.31421002 | 0.02354415 | B |
| $90^\circ$ | 0.00007618 | 0.00079724 | A |

This raises three questions.

1. Is mechanism A one choice among many, or is it forced by certain acceptance at the target? How many copies does a given tolerance require?
2. In mechanism B the angle $\alpha$ is a dial that sets the rotation. Can the same opening probability be obtained by reading copies of the state at angle $\alpha$, as mechanism A does?
3. How many copies does mechanism A need to be nowhere less selective than mechanism B?

Answers: mechanism A is forced on symmetric vectors (Theorem 1), and $K$ follows from the tolerance (Theorems 2 and 3). Mechanism B is impossible for every number of copies fixed in advance (Theorem 7). It is possible with a random number of copies (Theorem 8), and Theorem 9 bounds the price from below. For $F=100$ the answer to the third question is 71 (Theorem 10).

These are statements about quantum measurements. They say nothing about the interpretation that the book attaches to the lock.

## 2. Definitions

**States and effects.** $H$ is a complex Hilbert space of finite dimension $d\ge1$ with inner product antilinear in the first argument. A *unit* vector has norm 1. For $K\ge0$ write $u^K=u^{\otimes K}\in H^{\otimes K}$, with $H^{\otimes0}=\mathbb C$ and $u^0=1$. An *effect on $K$ copies* is an operator $E$ on $H^{\otimes K}$ with $0\le E\le I$. Its *acceptance* is $p_E(u)=\langle u^K,Eu^K\rangle$ at a unit vector $u$ and $\operatorname{Tr}(E\sigma^{\otimes K})$ at a density operator $\sigma$.

**Lock.** Fix a unit vector $v$, the *target*. Put $P=\lvert v^K\rangle\langle v^K\rvert$. A *$K$-copy lock* is an effect $E$ on $K$ copies with $p_E(v)=1$. The operator $P$ is a lock, and $p_P(u)=\lvert\langle u,v\rangle\rvert^{2K}$.

**Symmetric subspace.** $\Pi$ is the orthogonal projection of $H^{\otimes K}$ onto the symmetric subspace $\operatorname{Sym}^KH$, whose dimension is $D=\binom{K+d-1}K$.

**Overlap.** For a unit vector $u$ put $s=1-\lvert\langle u,v\rangle\rvert^2\in[0,1]$. If $d\ge2$ and $v'\perp v$ is a unit vector, the *great circle* through $v$ and $v'$ is $u(x)=\cos x\,v+\sin x\,v'$, $x\in\mathbb R$. On it $s=\sin^2x$. In the plane of the book $x=\alpha-\theta^\ast$.

**Fabry–Pérot profile.** For $F>0$ let

$$
G_F(s)=\sin^2\frac{\pi}{2(1+Fs)}=\cos^2\Bigl(\frac\pi2\cdot\frac{Fs}{1+Fs}\Bigr),\qquad B_F(x)=G_F(\sin^2x).
$$

The two forms agree because $\frac1{1+Fs}=1-\frac{Fs}{1+Fs}$. $B_F$ is the opening probability of mechanism B.

**Sequential test.** A family of positive operators $A_n,R_n$ on $H^{\otimes n}$, $n\ge0$, such that

$$
W_N=I-\sum_{n=0}^N(A_n+R_n)\otimes I^{\otimes(N-n)}\ge0\qquad\text{for all }N\ge0. \tag{1}
$$

$A_n$ and $R_n$ belong to the events "stop after exactly $n$ copies and accept" and "… and reject", and $W_N$ to "more than $N$ copies are read". For a unit vector $u$ put

$$
p(u)=\sum_n\langle u^n,A_nu^n\rangle,\qquad \mathbb P_u(T>N)=\langle u^N,W_Nu^N\rangle,\qquad \mathbb E_u[T]=\sum_{N\ge0}\mathbb P_u(T>N)\in[0,\infty].
$$

Here $T$ is the number of copies read. By (1), $\mathbb P_u(T=n)=\langle u^n,(A_n+R_n)u^n\rangle$, and $\mathbb P_u(T>N)$ does not increase with $N$. If the test may run forever with positive probability, then $\mathbb E_u[T]=\infty$. Stopping at $n=0$, before any copy is read, is allowed. For copies of a density operator $\sigma$ replace $\langle u^n,Xu^n\rangle$ by $\operatorname{Tr}(X\sigma^{\otimes n})$ everywhere. A $K$-copy effect is the case $A_K=E$, $R_K=I-E$, all others 0.

Every procedure that takes one fresh copy after another, with any joint quantum memory, adaptive choices and private randomness, gives such a family: the probability of stopping after $n$ copies with a given verdict is a nonnegative affine function of the state of these $n$ copies, and the probabilities of the events with $n\le N$ add up to at most 1. This translation is the physical assumption of the model.

**The mean count.** For $0<q<1$ and $0<\varepsilon<1$ let $K=\lceil\ln\varepsilon/\ln q\rceil$, so $K\ge1$ and $q^K\le\varepsilon<q^{K-1}$, and put

$$
\beta(q,\varepsilon)=K-1+\frac{q^{K-1}-\varepsilon}{q^{K-1}(1-q)}\in(K-1,K]. \tag{2}
$$

## 3. Results

**Theorem 1 (the forced lock).** Let $K\ge1$.

1. The $K$-copy locks are exactly the operators $P+E'$ with $0\le E'\le I-P$. Hence every lock $E$ satisfies $E\ge P$ and $p_E(u)\ge\lvert\langle u,v\rangle\rvert^{2K}$ for every unit $u$.
2. Equality holds for all unit $u$ if and only if $E\Pi=P$, equivalently $E=P+E'$ with $0\le E'\le I-\Pi$. For a set $S$ of unit vectors, equality on $S$ holds if and only if $Eu^K=Pu^K$ for all $u\in S$.
3. Let $S$ be a set of unit vectors. "Every lock with equality on $S$ satisfies $E\Pi=P$" holds if and only if no nonzero homogeneous polynomial of degree $K$ on $H$ vanishes on $S\cup\lbrace v\rbrace$. For $d=2$ this means that $S$ contains at least $K$ states other than $v$, counted up to phase.
4. The average of $p_E$ over the unit sphere of $H$ is at least $1/\binom{K+d-1}K$, with equality if and only if $E\Pi=P$. The average over a great circle through $v$ is at least $\binom{2K}K/4^K$.
5. Let $d\ge2$ and $0<\eta<1$. Among the $K$-copy effects with $p_E(v)\ge1-\eta$ there is none whose acceptance is least at every $u$.

By part 5 it is the certainty at the target that singles out one lock.

**Theorem 2 (fixed number of copies).** Let $d\ge2$, $0\le q<1$ and $0\le\varepsilon\le1$. For $K\ge0$, some $K$-copy lock accepts every unit $u$ with $\lvert\langle u,v\rangle\rvert^2\le q$ with probability at most $\varepsilon$ if and only if $q^K\le\varepsilon$ (with $0^0=1$). For $0<q<1$ and $0<\varepsilon\le1$ the least such $K$ is

$$
\Bigl\lceil\frac{\ln\varepsilon}{\ln q}\Bigr\rceil .
$$

The same holds if only the $u$ on one great circle through $v$ are considered, and if all density operators $\sigma$ with $\langle v,\sigma v\rangle\le q$ are considered.

The excluded cases differ: for $q=0$ and $\varepsilon<1$ one copy is needed, for $\varepsilon=0<q$ no number suffices, and for $d=1$ there is nothing to reject.

**Theorem 3 (random number of copies).** Let $d\ge2$, $0<q<1$, $0<\varepsilon<1$, and let a sequential test have $p(v)=1$. Suppose that

- (i) $p(u)\le\varepsilon$ for every unit $u$ with $\lvert\langle u,v\rangle\rvert^2=q$, or
- (ii) $p(\sigma)\le\varepsilon$ for one density operator $\sigma=q\lvert v\rangle\langle v\rvert+(1-q)\tau$ with $\langle v,\tau v\rangle=0$.

Then

$$
\mathbb E_v[T]\ge\beta(q,\varepsilon)\ge\frac{\ln\varepsilon}{\ln q}.
$$

The first bound is attained by using $P$ on $K-1$ or on $K$ copies, chosen by a private coin. This test accepts every $\sigma$ with $\langle v,\sigma v\rangle\le q$ with probability at most $\varepsilon$.

So random stopping saves less than one copy on average. In (i) the words "every unit $u$" include all relative phases, and they cannot be weakened to finitely many states:

**Proposition 4.** Let $u_1,\dots,u_k$ be unit vectors, none proportional to $v$. There is a sequential test with $p(v)=1$, $\mathbb E_v[T]<\infty$ and $p(u_1)=\dots=p(u_k)=0$. Its mean cost at $v$ does not depend on any tolerance $\varepsilon$, whereas $\beta(q,\varepsilon)\to\infty$ as $\varepsilon\to0$.

For $k=1$ and overlap $q$ the mean is $\frac1{1-q}$. For the two states $\sqrt q\,v\pm\sqrt{1-q}\,v'$, all those of overlap $q$ on a great circle, it is $2\,\frac{(1-q)^2+q^2}{(1-q)^2}$. Section 5 also gives variants that stop on every input.

**Theorem 5 (mixed target).** Let $\rho$ be a density operator, $S$ the projection onto its support, $r=\operatorname{rank}\rho$.

1. For $K\ge1$ and an effect $E$ on $K$ copies, $\operatorname{Tr}(E\rho^{\otimes K})=1$ if and only if $E\ge S^{\otimes K}$. Then $\operatorname{Tr}(E\sigma^{\otimes K})\ge(\operatorname{Tr}S\sigma)^K$ for every density operator $\sigma$.
2. Let $E\ge S^{\otimes K}$. Equality for all pure $\sigma$ holds if and only if $E\Pi=S^{\otimes K}\Pi$. Equality for one $\sigma$ of full rank forces $E=S^{\otimes K}$.
3. If $r<d$, the count of Theorem 2 holds with $\operatorname{Tr}(E\rho^{\otimes K})=1$ in place of $p_E(v)=1$ and $\operatorname{Tr}S\sigma\le q$ in place of the overlap condition. If a sequential test has $p(\rho)=1$ and $p(\sigma)\le\varepsilon$ for one $\sigma=q\rho+(1-q)\tau$ with $S\tau=0$, $0<q,\varepsilon<1$, then $\mathbb E_\rho[T]\ge\beta(q,\varepsilon)$, and this is attained. If $r=d$, the only effect with $\operatorname{Tr}(E\rho^{\otimes K})=1$ is $I$.
4. The statement with the fidelity between $\rho$ and $\sigma$ in place of $\operatorname{Tr}S\sigma$ is false.
5. The copies must be independent. Let $d\ge2$, $K\ge1$, $0\le q\le1$. Among all states $\omega$ on $H^{\otimes K}$ whose one-copy marginals have overlap at most $q$ with $v$, the largest acceptance of a lock is at least $q$, and for the lock $P$ it is exactly $q$. So against correlated copies the best guarantee is $q$ for every $K$.

**Theorem 6 (acceptances that depend on the overlap only).** Let $d\ge2$, $K\ge0$ and $g:[0,1]\to\mathbb R$. There is an effect $E$ on $K$ copies with $p_E(u)=g(1-\lvert\langle u,v\rangle\rvert^2)$ for all unit $u$ if and only if

$$
g(s)=\sum_{j=0}^K\beta_j\binom Kjs^j(1-s)^{K-j}\qquad\text{with all }\beta_j\in[0,1].
$$

Every such $g$ is obtained by measuring each copy separately with $\lbrace\lvert v\rangle\langle v\rvert,I-\lvert v\rangle\langle v\rvert\rbrace$ and accepting with probability $\beta_j$ when the outcome "not $v$" occurs $j$ times. The locks among these effects are those with $\beta_0=1$. The least one has $\beta=(1,0,\dots,0)$.

**Theorem 7 (mechanism B needs an unbounded number of copies).** Let $d\ge2$, $F>0$, $K\ge0$ and let $X$ be any operator on $H^{\otimes K}$. Then $\langle u(x)^K,Xu(x)^K\rangle=B_F(x)$ holds for only finitely many $x$ modulo $\pi$. In particular $B_F$ is not the acceptance on the great circle of an effect on a number of copies fixed in advance.

**Theorem 8 (mechanism B with a random number of copies).** Let $F>0$. There is a sequential test that uses only the one-copy measurement $\lbrace\lvert v\rangle\langle v\rvert,I-\lvert v\rangle\langle v\rvert\rbrace$ and private randomness, stops with probability 1 on every input, and satisfies for every unit $u$ in every dimension

$$
p(u)=G_F(s),\qquad \mathbb E_u[T]=\frac{\pi^2}4\,F\,\frac{1+2Fs}{(1+Fs)^2}\le\frac{\pi^2}4F .
$$

Stop it after $K$ copies and accept if it has not finished by then. This is a $K$-copy lock $E_K$ with

$$
G_F(s)\le p_{E_K}(u)\le G_F(s)+6.3\Bigl(1+\frac1{2F}\Bigr)^{-(K+1)} .
$$

So for $0<\delta<1$ any number $K\ge(2F+1)\ln(6.3/\delta)$ of copies reproduces mechanism B within $\delta$ at all states, with certain acceptance at the target.

**Theorem 9 (the order $F$ is necessary).** Let $d\ge2$ and consider a sequential test, with acceptance $p(x)$ and mean cost $M(x)=\mathbb E_{u(x)}[T]$ on a great circle through $v$.

1. If $p=B_F$, then $M(x)\ge\dfrac{\pi^2F^2s(1-s)}{(1+Fs)^4}$, $s=\sin^2x$, at every $x$ that has a neighbourhood on which $M$ is bounded, and $\sup_xM(x)\ge\dfrac{27\pi^2}{256}\Bigl(F-\dfrac13\Bigr)$.
2. If $F\ge1$, $0\le\delta<\sin^2\frac\pi8$ and $\lvert p-B_F\rvert\le\delta$ on the circle, then $\sup_xM(x)\ge F\Bigl(\dfrac12-\dfrac4\pi\arcsin\sqrt\delta\Bigr)^2$. For a $K$-copy effect this is a lower bound for $K$.

Since $\frac{27\pi^2}{256}=1.0409\ldots$ and $\frac{\pi^2}4=2.4674\ldots$, the best possible worst-case mean for mechanism B lies between $1.04(F-\frac13)$ and $2.47F$.

**Theorem 10 (comparison of A and B).** Let $d\ge2$, and for $F>0$ and $y>0$ put

$$
L(y)=-\ln\sin^2\frac\pi{2(1+y)},\qquad h(y)=\frac{L(y)}y,\qquad K_F=\sup_{0<s<1}\frac{\ln G_F(s)}{\ln(1-s)}=\sup_{0<s<1}\frac{L(Fs)}{-\ln(1-s)} .
$$

1. A $K$-copy lock with acceptance at most $B_F$ on the great circle exists if and only if $K\ge K_F$. Then $P$ is one, and $p_P(u)\le G_F(s)$ on the whole state space. Every sequential test with $p(v)=1$ and $p(u)\le G_F(s)$ for all unit $u$ has $\mathbb E_v[T]\ge K_F$.
2. $h$ has exactly one maximum point $y_0$. With $\psi_0=\frac\pi{2(1+y_0)}$ the maximum is $c=h(y_0)=\frac4\pi\psi_0^2\cot\psi_0$. Numerically $y_0=1.40918028\ldots$ and $c=0.709046929\ldots$. In the variable $x=\sqrt y$ the maximum is at $\sqrt{y_0}=1.1870889\ldots$
3. $K_F$ is strictly increasing in $F$. It satisfies $K_F<cF$ for all $F$ and $K_F\ge cF\sqrt{1-y_0/F}$ for $F>y_0$. As $F\to\infty$, $cF-K_F\to\frac{cy_0}2=0.499587\ldots$
4. $70.40<K_{100}<70.41$, so for $F=100$ exactly 71 copies are needed. $K_{17.60}<12<K_{17.61}$, so $\cos^{24}x\le B_F(x)$ for all $x$ if $F\le17.60$, and this fails for some $x$ if $F\ge17.61$.

The decimals in parts 2 and 3 and the bounds in part 4 come from a computation in interval arithmetic with outward rounding (Section 11). Everything else is proved by hand below.

**What this means for the book.** Once $K$ is fixed, mechanism A is the only least lock, up to a part that no product state $u^K$ can see. The value $K=12$ is a choice. It is the least number for a tolerance $\varepsilon$ at overlap $q$ exactly when $q^{12}\le\varepsilon<q^{11}$. With $F=100$, twelve copies are not enough to beat mechanism B everywhere, as the rows for $15^\circ$ and $60^\circ$ show, and 71 are. With twelve copies A is nowhere less selective than B up to $F=17.60$. Mechanism B for $F=100$ can be run on copies of the state with at most 246.8 copies on average, and no test does it with a worst-case mean below 103.7. With 1296 copies fixed in advance one reaches it within $0.01$.

## 4. Preparations and proof of Theorem 1

**Symmetric vectors and polynomials.** Fix an orthonormal basis $e_1,\dots,e_d$ of $H$. For $\alpha\in\mathbb N^d$ with $\lvert\alpha\rvert=K$ let $D_\alpha$ be the normalised sum of all distinct tensor products of basis vectors that contain $e_i$ exactly $\alpha_i$ times. These vectors are an orthonormal basis of $\operatorname{Sym}^KH$, and $\langle D_\alpha,u^K\rangle=\sqrt{K!/\alpha!}\,u_1^{\alpha_1}\cdots u_d^{\alpha_d}$. Hence $\xi\mapsto f_\xi$, $f_\xi(u)=\langle\xi,u^K\rangle$, is a bijection from $\operatorname{Sym}^KH$ onto the homogeneous polynomials of degree $K$ in $u_1,\dots,u_d$. A vector $\xi$ is orthogonal to all $u^K$ with $u\in S$ exactly if $f_\xi$ vanishes on $S$. So for every set $S\subseteq H$:

$$
\operatorname{span}\lbrace u^K:u\in S\rbrace=\operatorname{Sym}^KH\iff\text{no nonzero homogeneous polynomial of degree }K\text{ vanishes on }S. \tag{3}
$$

In particular the powers of all unit vectors span $\operatorname{Sym}^KH$. So do the powers of the unit vectors in a nonempty open part of the unit sphere, because a homogeneous polynomial that vanishes there vanishes on an open cone. For $d=2$ so do the powers of the real unit vectors, because a polynomial that vanishes on $\mathbb R^2$ is 0.

**Part 1.** Let $E$ be a lock. Then $I-E\ge0$ and $\langle v^K,(I-E)v^K\rangle=0$, so $(I-E)^{1/2}v^K=0$ and $Ev^K=v^K$. As $E$ is self-adjoint, $EP=PE=P$ and $E=P+E'$ with $E'=(I-P)E(I-P)$. From $0\le E\le I$ we get $0\le E'\le I-P$. Conversely, if $0\le E'\le I-P$, then $0\le P+E'\le I$ and $\langle v^K,E'v^K\rangle\le\langle v^K,(I-P)v^K\rangle=0$, so $P+E'$ is a lock. The inequality for $p_E$ is $\langle u^K,Eu^K\rangle\ge\langle u^K,Pu^K\rangle=\lvert\langle v,u\rangle\rvert^{2K}$.

Both bounds on $E$ are used. For $K=1$ and $w=v+v'$ the operator $\lvert w\rangle\langle w\rvert\ge0$ has value 1 at $v$ and value 0 at $u=(v-v')/\sqrt2$, although $\lvert\langle u,v\rangle\rvert^2=\frac12$. It is not $\le I$. Without $E\ge0$ take $P-t(I-P)$ with $t>0$.

**Part 2.** Let $\Delta=E-P\ge0$. Equality at $u$ means $\langle u^K,\Delta u^K\rangle=0$, that is $\Delta^{1/2}u^K=0$, that is $\Delta u^K=0$. By (3) this holds for all unit $u$ exactly if $\Delta\Pi=0$, and $P\Pi=P$ since $v^K\in\operatorname{Sym}^KH$. If $\Delta\Pi=0$, then $\Pi\Delta=0$ and $\Delta=(I-\Pi)\Delta(I-\Pi)\le I-\Pi$, because $\Delta\le I-P\le I$. Conversely $0\le\Delta\le I-\Pi$ gives $\Pi\Delta\Pi=0$, so $\Delta^{1/2}\Pi=0$ and $\Delta\Pi=0$.

**Part 3.** Equality at $v$ always holds. Let $V$ be the span of the $u^K$ with $u\in S\cup\lbrace v\rbrace$. By part 2, equality on $S$ means that $\Delta$ vanishes on $V$. If $V=\operatorname{Sym}^KH$, this gives $\Delta\Pi=0$. Otherwise choose a unit vector $\xi\in\operatorname{Sym}^KH$ orthogonal to $V$. Then $P+\lvert\xi\rangle\langle\xi\rvert$ is a lock by part 1, it has equality on $S$, and $(P+\lvert\xi\rangle\langle\xi\rvert)\Pi\ne P$. Now use (3). For $d=2$ a nonzero form of degree $K$ in two variables vanishes on at most $K$ lines, and any $K$ or fewer lines are zeros of a nonzero form of degree $K$, namely a product of linear forms with repetitions. So $S\cup\lbrace v\rbrace$ must contain at least $K+1$ pairwise non-proportional vectors.

For $d\ge3$ no number of states is enough by itself. For $d=3$, $K=2$ all states with $u_1^2+u_2^2=u_3^2$ together span only 5 of the 6 dimensions, and if $v$ is one of them they do not decide the lock.

**Part 4.** Integrating over the unit sphere with the invariant probability measure gives $\int\lvert u^K\rangle\langle u^K\rvert\,du=\Pi/D$ by Schur's lemma, since $\operatorname{Sym}^KH$ is an irreducible representation of $U(d)$. So the average of $p_P$ is $\operatorname{Tr}(P\Pi)/D=1/D$. The function $p_E-p_P$ is continuous and nonnegative. Its average is 0 only if it vanishes identically, and then part 2 applies. On the great circle the average of $\cos^{2K}$ is $\binom{2K}K/4^K$.

**Part 5.** Let $u$ be a unit vector with $\lvert\langle u,v\rangle\rvert^{2K}\le\eta$. The vector $\zeta=v^K-\langle u^K,v^K\rangle u^K$ is orthogonal to $u^K$, and $\lVert\zeta\rVert^2=\langle\zeta,v^K\rangle=1-\lvert\langle u,v\rangle\rvert^{2K}\ge1-\eta>0$. The projection onto $\mathbb C\zeta$ accepts $v$ with probability $\lvert\langle\zeta,v^K\rangle\rvert^2/\lVert\zeta\rVert^2\ge1-\eta$ and $u$ with probability 0. So an effect $E_0$ with the least acceptance at every state would have $p_{E_0}(u)=0$, that is $E_0u^K=0$, for all these $u$. They contain the open set $\lvert\langle u,v\rangle\rvert^{2K}<\eta$ of the sphere, which is not empty as $d\ge2$. By (3), $E_0\Pi=0$ and $p_{E_0}(v)=0<1-\eta$, a contradiction. $\square$

## 5. The number of copies: Theorems 2 and 3, Proposition 4

**Proof of Theorem 2.** $P$ accepts with probability $\lvert\langle u,v\rangle\rvert^{2K}\le q^K$, or $\langle v,\sigma v\rangle^K\le q^K$. So $q^K\le\varepsilon$ is sufficient. Conversely $u=\sqrt q\,v+\sqrt{1-q}\,v'$ is admissible and lies on the great circle, and by Theorem 1 every $K$-copy lock accepts it with probability at least $q^K$. For $K=0$ the only lock is the number 1. For $0<q<1$ and $\varepsilon>0$ the condition $q^K\le\varepsilon$ means $K\ge\ln\varepsilon/\ln q$, because $\ln q<0$. $\square$

**Lemma A.** Let $0<q,\varepsilon<1$, $t_n\ge0$ for $n\ge0$, $\sum_nt_n=1$ and $\sum_nq^nt_n\le\varepsilon$. Then $\sum_nn\,t_n\ge\beta(q,\varepsilon)\ge\ln\varepsilon/\ln q$.

*Proof.* Let $\ell:[0,\infty)\to(0,1]$ be the piecewise linear function with $\ell(n)=q^n$ for integers $n\ge0$. It is convex and strictly decreasing, and $\ell(t)\ge q^t$ because $t\mapsto q^t$ is convex. Let $\tau=\sum_nn\,t_n$. If $\tau=\infty$, there is nothing to prove. Otherwise Jensen's inequality gives $\varepsilon\ge\sum t_n\ell(n)\ge\ell(\tau)$, hence $\tau\ge\ell^{-1}(\varepsilon)$. As $q^K\le\varepsilon<q^{K-1}$, the point $\ell^{-1}(\varepsilon)$ lies in $(K-1,K]$, where $\ell(t)=q^{K-1}-(t-K+1)q^{K-1}(1-q)$. So $\ell^{-1}(\varepsilon)=\beta(q,\varepsilon)$. Finally $q^{\beta(q,\varepsilon)}\le\ell(\beta(q,\varepsilon))=\varepsilon$. $\square$

**Proof of Theorem 3.** Let $t_n=\langle v^n,A_nv^n\rangle$. Then $\sum_nt_n=p(v)=1$. Since $t_n\le\mathbb P_v(T=n)$ and $\sum_n\mathbb P_v(T=n)\le1$, we get $\mathbb P_v(T=n)=t_n$ for all $n$ and $\mathbb E_v[T]=\sum_nn\,t_n$. By Lemma A it is enough to show $\sum_nq^nt_n\le\varepsilon$.

(i) Let $u_\varphi=\sqrt q\,v+\sqrt{1-q}\,e^{i\varphi}v'$. Let $D^{(n)}_j$ be the normalised symmetric vector in $H^{\otimes n}$ with $j$ factors $v'$ and $n-j$ factors $v$. Then $u_\varphi^n=\sum_je^{ij\varphi}\sqrt{\tbinom njq^{n-j}(1-q)^j}\,D^{(n)}_j$. The average over $\varphi$ removes the mixed terms:

$$
\frac1{2\pi}\int_0^{2\pi}\langle u_\varphi^n,A_nu_\varphi^n\rangle\,d\varphi=\sum_j\binom njq^{n-j}(1-q)^j\langle D^{(n)}_j,A_nD^{(n)}_j\rangle\ge q^nt_n. \tag{4}
$$

Each $u_\varphi$ has overlap $q$ with $v$. Summing over $n$ with monotone convergence gives $\varepsilon\ge\sum_nq^nt_n$.

(ii) From $\sigma\ge q\lvert v\rangle\langle v\rvert\ge0$ follows $\sigma^{\otimes n}\ge q^n\lvert v^n\rangle\langle v^n\rvert$, and $\varepsilon\ge\sum_n\operatorname{Tr}(A_n\sigma^{\otimes n})\ge\sum_nq^nt_n$.

*Attainment.* Choose $\lambda\in(0,1]$ with $(1-\lambda)q^{K-1}+\lambda q^K=\varepsilon$. Use $P$ on $K$ copies with probability $\lambda$ and on $K-1$ copies otherwise. The mean is $K-1+\lambda=\beta(q,\varepsilon)$, and a state $\sigma$ with $\langle v,\sigma v\rangle\le q$ is accepted with probability at most $\varepsilon$. $\square$

**Proof of Proposition 4.** For each $i$ there is a linear form $\lambda_i$ on $H$ with $\lambda_i(u_i)=0$ and $\lambda_i(v)\ne0$. The product $f=\lambda_1\cdots\lambda_k$ is homogeneous of degree $k$, vanishes at all $u_i$, and $f(v)\ne0$. By Section 4, $f(x)=\langle\xi,x^k\rangle$ for some $\xi\in\operatorname{Sym}^kH$. Measure the projection onto $\mathbb C\xi$ on successive blocks of $k$ fresh copies until it gives a positive result, and then accept. For $v$ each block succeeds with probability $\gamma=\lvert f(v)\rvert^2/\lVert\xi\rVert^2>0$. So $p(v)=1$ and $\mathbb E_v[T]=k/\gamma$. For $u_i$ no block ever succeeds, so the test never accepts and never stops. $\square$

*Examples.* For $u=\sqrt q\,v+\sqrt{1-q}\,v'$ take $\xi=w=\sqrt{1-q}\,v-\sqrt q\,v'$, which is orthogonal to $u$. Then $\gamma=1-q$. For the pair $\sqrt q\,v\pm\sqrt{1-q}\,v'$ take $\xi=(1-q)\,v\otimes v-q\,v'\otimes v'$, which is orthogonal to $u\otimes u$ for both signs. Then $\gamma=\frac{(1-q)^2}{(1-q)^2+q^2}$.

*Variants that stop on every input.* Measure once as in the examples and accept on a positive result. Otherwise read $m$ further copies and accept if and only if the projector onto $v^m$ gives a positive result. Again $p(v)=1$, and now the listed states are accepted with probability $q^m=\varepsilon$. The mean is $1+mq$ for one state and $2+m\frac{q^2}{(1-q)^2+q^2}$ for the pair, against $\beta(q,q^m)=m$. For $q=\frac1{10}$ this is $1.2<2$ for one state with $m=2$, and $2.061<5$ for the pair with $m=5$. Every other state $u$ of overlap $q$ is accepted with probability above $q^m$, because $u$, respectively $u\otimes u$, is not orthogonal to $\xi$. This agrees with Theorem 3.

## 6. Mixed targets: Theorem 5

**Part 1.** The support projection of $\rho^{\otimes K}$ is $S^{\otimes K}$. If $\operatorname{Tr}((I-E)\rho^{\otimes K})=0$, then $(I-E)^{1/2}(\rho^{\otimes K})^{1/2}=0$, so $(I-E)S^{\otimes K}=0$. As in Theorem 1, $E=S^{\otimes K}+(I-S^{\otimes K})E(I-S^{\otimes K})\ge S^{\otimes K}$. Conversely $1\ge\operatorname{Tr}(E\rho^{\otimes K})\ge\operatorname{Tr}(S^{\otimes K}\rho^{\otimes K})=1$. The inequality at $\sigma$ follows from $E\ge S^{\otimes K}$.

**Part 2.** Put $\Delta=E-S^{\otimes K}\ge0$. For pure $\sigma=\lvert u\rangle\langle u\rvert$ equality means $\Delta u^K=0$, and (3) gives $\Delta\Pi=0$. If $\sigma$ has full rank, then $\sigma^{\otimes K}\ge aI$ with some $a>0$, and $0=\operatorname{Tr}(\Delta\sigma^{\otimes K})\ge a\operatorname{Tr}\Delta$ gives $\Delta=0$.

**Part 3.** The effect $S^{\otimes K}$ accepts $\sigma$ with probability $(\operatorname{Tr}S\sigma)^K\le q^K$. If $r<d$, choose a unit vector $b$ in the kernel of $\rho$. The state $\sigma=q\rho+(1-q)\lvert b\rangle\langle b\rvert$ has $\operatorname{Tr}S\sigma=q$, and part 1 gives the lower bound $q^K$. For a sequential test put $t_n=\operatorname{Tr}(A_n\rho^{\otimes n})$. As in the proof of Theorem 3, $\sum t_n=1$ and $\mathbb E_\rho[T]=\sum_nn\,t_n$. From $\sigma\ge q\rho\ge0$ follows $\sigma^{\otimes n}\ge q^n\rho^{\otimes n}$, hence $\varepsilon\ge\sum_nq^nt_n$, and Lemma A applies. The coin between $S^{\otimes(K-1)}$ and $S^{\otimes K}$ attains the bound. If $r=d$, then $S=I$ and $E\ge I$.

**Part 4.** Let $d=2$, $\rho=\operatorname{diag}(1-t,t)$ with $0<t<1$ and $\sigma=\lvert e_2\rangle\langle e_2\rvert$. The fidelity is $\langle e_2,\rho e_2\rangle=t$, which can be as small as one likes. But $\rho$ has full rank, so the only admissible effect is $I$, and $\sigma$ is always accepted.

**Part 5.** Let $w\perp v$ be a unit vector and $\omega=q\lvert v^K\rangle\langle v^K\rvert+(1-q)\lvert w^K\rangle\langle w^K\rvert$. Every one-copy marginal is $q\lvert v\rangle\langle v\rvert+(1-q)\lvert w\rangle\langle w\rvert$ and has overlap $q$ with $v$. Every lock $E\ge P$ accepts $\omega$ with probability at least $\operatorname{Tr}(P\omega)=q$. In the other direction $P\le\lvert v\rangle\langle v\rvert\otimes I^{\otimes(K-1)}$, so $P$ accepts any $\omega$ whose first marginal has overlap at most $q$ with probability at most $q$. $\square$

## 7. Fixed numbers of copies: Theorems 6 and 7

**Proof of Theorem 6.** The described procedure has acceptance $\sum_j\beta_j\binom Kjs^j(1-s)^{K-j}$ at every unit $u$, since the outcome "not $v$" has probability $s$ on each copy. Conversely, let $E$ be an effect with $p_E(u)=g(s)$. Apply $E$ to $u_\varphi=\sqrt{1-s}\,v+\sqrt s\,e^{i\varphi}v'$ and average over $\varphi$ as in (4). This gives $g(s)=\sum_j\binom Kjs^j(1-s)^{K-j}\langle D^{(K)}_j,ED^{(K)}_j\rangle$, and the numbers $\langle D^{(K)}_j,ED^{(K)}_j\rangle$ lie in $[0,1]$. The polynomials $s^j(1-s)^{K-j}$ are linearly independent, so the $\beta_j$ are determined by $g$, and $\beta_0=g(0)=p_E(v)$. $\square$

So $B_F$ is not the acceptance of a fixed number of copies on the whole state space, because $G_F$ is not a polynomial. On one great circle more functions occur. *Example:* for $K=2$ the projection onto the span of $(v\otimes v'+v'\otimes v)/\sqrt2$ and $(v\otimes v+v'\otimes v')/\sqrt2$ has acceptance $\frac12(1+\sin^22x)$ at $u(x)$. As a polynomial in $s$ this has the Bernstein coefficients $\frac12,\frac32,\frac12$. Therefore the great circle needs its own argument.

**Proof of Theorem 7.** Let $f(x)=\langle u(x)^K,Xu(x)^K\rangle$. Expanding $u(x)^K$ in tensor products of $v$ and $v'$ gives $f(x)=\sum_{m=0}^{2K}c_m\cos^{2K-m}x\sin^mx$ with $c_m\in\mathbb C$. Both $f$ and $B_F$ are real-analytic and $\pi$-periodic. Suppose that they agree at infinitely many points of the compact circle $\mathbb R/\pi\mathbb Z$. These points accumulate, so $f=B_F$ everywhere. As $B_F$ is even, it equals the even part of $f$:

$$
G_F(s)=Q(s),\qquad Q(s)=\sum_{i=0}^Kc_{2i}(1-s)^{K-i}s^i\qquad(0\le s\le1).
$$

$Q$ is a polynomial, and $G_F$ is real-analytic on $(-1/F,\infty)$, so $Q=G_F$ on $[0,\infty)$. As $s\to\infty$, $G_F(s)=\sin^2\frac\pi{2(1+Fs)}\to0$. A polynomial that tends to 0 at infinity is 0. But $Q(0)=G_F(0)=1$. $\square$

The condition $F>0$ is needed, as $B_0=1$ is the acceptance of $I$. Agreement at a few points does occur. For $F=1$, $K=1$ the effect $\lvert v\rangle\langle v\rvert+\frac12\lvert v'\rangle\langle v'\rvert$ has acceptance $1-\frac s2$, and $G_1(s)=1,\frac34,\frac12$ at $s=0,\frac12,1$. These are four angles modulo $\pi$.

## 8. A random number of copies: Theorem 8

Write $w=\frac{Fs}{1+Fs}$, so $G_F(s)=\cos^2\frac{\pi w}2$.

**The $w$-coin.** Repeat the following round. With probability $\frac1{1+F}$ return 0. Otherwise measure a fresh copy. Return 1 if the outcome is "not $v$", which has probability $s$. If the outcome is "$v$", start the next round. A round is followed by another one with probability $a(1-s)<1$, where $a=\frac F{1+F}$. So the coin stops almost surely, it shows 1 with probability $\frac{as}{1-a(1-s)}=w$, and the mean number of rounds is $\frac1{1-a(1-s)}=\frac{1+F}{1+Fs}$. Each round reads a copy with probability $a$, independently of the earlier rounds. So one coin reads $\frac F{1+Fs}$ copies on average.

**The test.** For $k\ge1$ and $i\in\lbrace1,2\rbrace$ draw independent private bits that are 1 with probability $(2k-1)^{-2}$. The sum of these probabilities is $2\cdot\frac{\pi^2}8=\frac{\pi^2}4$. So almost surely only finitely many bits are 1, and the set of the *selected* indices $(k,i)$ is drawn before any copy is read. For each selected index toss a $w$-coin, and if it shows 1 toss a second one. The index *fails* if both show 1. Accept if and only if no index fails. All selected indices are processed, also after a failure.

An index $(k,i)$ is selected and fails with probability $\frac{w^2}{(2k-1)^2}$, independently of the others. By Euler's product for the cosine the acceptance is

$$
\prod_{k\ge1}\Bigl(1-\frac{w^2}{(2k-1)^2}\Bigr)^2=\cos^2\frac{\pi w}2=G_F(s).
$$

A selected index uses $1+w$ coins on average, and whether the second coin is tossed does not depend on the copies that it would read. Therefore

$$
\mathbb E_u[T]=\frac{\pi^2}4(1+w)\frac F{1+Fs}=\frac{\pi^2}4F\,\frac{1+2Fs}{(1+Fs)^2}\le\frac{\pi^2}4F,
$$

because $1+w=\frac{1+2Fs}{1+Fs}$ and $1+2y\le(1+y)^2$. The operator $A_n$ of this test is a combination of the products of $n$ factors $\lvert v\rangle\langle v\rvert$ or $I-\lvert v\rangle\langle v\rvert$. The coefficient of a product is the probability that the private bits lead to stopping after $n$ copies with acceptance when the outcomes are the given ones. $R_n$ is built in the same way, and (1) holds. For copies of a mixed state everything remains true with $s=1-\langle v,\sigma v\rangle$.

**Truncation.** Follow the test, but accept as soon as copy number $K+1$ would be needed. The corresponding effect on $K$ copies is $E_K=\sum_{n\le K}A_n\otimes I^{\otimes(K-n)}+W_K$. The change can only turn a rejection into an acceptance, and only if $T>K$. So $G_F(s)\le p_{E_K}(u)\le G_F(s)+\mathbb P_u(T>K)$. At $u=v$ we have $s=0$, every coin shows 0, and the test accepts with certainty.

**Tail.** Let $\zeta=1+\frac1{2F}$ and $t=(2F+1)s$. For one $w$-coin that reads $N$ copies let $g_0$ and $g_1$ be the expectations of $\zeta^N$ on the events "shows 0" and "shows 1". Summing over the rounds gives

$$
g_0=\frac{1-a}{1-a\zeta(1-s)},\qquad g_1=\frac{a\zeta s}{1-a\zeta(1-s)} .
$$

Here $a\zeta=\frac{2F+1}{2F+2}<1$ and $1-a\zeta(1-s)=\frac{1+t}{2F+2}$, so $g_0=\frac2{1+t}$ and $g_1=\frac t{1+t}$. The copies read for one selected index have the generating function

$$
g_0+g_1(g_0+g_1)=\frac2{1+t}+\frac{t(2+t)}{(1+t)^2}=1+\frac{1+2t}{(1+t)^2}\le2 .
$$

Hence

$$
\mathbb E_u[\zeta^T]\le\prod_{k\ge1}\Bigl(1+\frac{2-1}{(2k-1)^2}\Bigr)^2=\cosh^2\frac\pi2=6.2959\ldots<6.3,
$$

and by Markov's inequality $\mathbb P_u(T\ge K+1)\le6.3\,\zeta^{-(K+1)}$. Since $\ln(1+z)\ge\frac z{1+z}$, we have $\ln\zeta\ge\frac1{2F+1}$. So $K\ge(2F+1)\ln(6.3/\delta)$ makes the bound at most $\delta$. $\square$

## 9. The lower bound: Theorem 9

**Lemma B.** Let $J$ be an open interval and suppose $M(x)=\mathbb E_{u(x)}[T]\le M_0<\infty$ on $J$. Then the acceptance $p(x)$ is continuously differentiable on $J$, with

$$
p'(x)^2\le4\,p(x)\,(1-p(x))\,M(x), \tag{5}
$$

and $\bigl\lvert\arccos\sqrt{p(x_2)}-\arccos\sqrt{p(x_1)}\bigr\rvert\le\sqrt{M_0}\,\lvert x_2-x_1\rvert$ for $x_1,x_2\in J$.

*Proof.* Write $u=u(x)$, $U_n=u^{\otimes n}$, and a prime for $d/dx$. Then $\lVert u\rVert=\lVert u'\rVert=1$ and $\langle u,u'\rangle=0$.

*Step 1.* Put $J_n=\langle U_n',W_nU_n'\rangle\ge0$. As $U_0=1$ is constant, $J_0=0$. For $n\ge1$ we have $W_{n-1}\otimes I=W_n+A_n+R_n$ and $U_n'=U_{n-1}'\otimes u+U_{n-1}\otimes u'$. The mixed terms contain the factor $\langle u,u'\rangle=0$. So

$$
\langle U_n',(A_n+R_n)U_n'\rangle+J_n=\langle U_n',(W_{n-1}\otimes I)U_n'\rangle=J_{n-1}+\mathbb P_u(T>n-1).
$$

Sum over $1\le n\le N$ and put $b_N=\sum_{n\le N}\langle U_n',A_nU_n'\rangle$, $c_N=\sum_{n\le N}\langle U_n',R_nU_n'\rangle$. Then

$$
b_N+c_N\le\sum_{n<N}\mathbb P_u(T>n)\le M(x). \tag{6}
$$

*Step 2.* Let $\alpha_N=\sum_{n\le N}\langle U_n,A_nU_n\rangle$ and $\rho_N=\sum_{n\le N}\langle U_n,R_nU_n\rangle$, so $\alpha_N+\rho_N=1-\mathbb P_u(T>N)$. As $\mathbb P_u(T>n)$ does not increase in $n$, $(N+1)\,\mathbb P_u(T>N)\le M_0$. Hence $\alpha_N\to p$ and $\rho_N\to1-p$ uniformly on $J$. For $N<N'$ the Cauchy–Schwarz inequality for the positive forms $A_n$ and then for the sum gives

$$
\lvert\alpha_{N'}'-\alpha_N'\rvert\le2\Bigl(\sum_{N<n\le N'}\langle U_n',A_nU_n'\rangle\Bigr)^{1/2}\Bigl(\sum_{N<n\le N'}\langle U_n,A_nU_n\rangle\Bigr)^{1/2}\le2\sqrt{M_0}\,\sqrt{\mathbb P_u(T>N)}\le\frac{2M_0}{\sqrt{N+1}} .
$$

So $\alpha_N'$ converges uniformly, $p$ is continuously differentiable and $\alpha_N'\to p'$. In the same way $\rho_N'\to-p'$.

*Step 3.* The same inequality for all terms $n\le N$ gives $\alpha_N'^2\le4\alpha_Nb_N$ and $\rho_N'^2\le4\rho_Nc_N$. The sequences $b_N,c_N$ increase. Let $b,c$ be their limits, so $b+c\le M(x)$ by (6). In the limit $p'^2\le4pb$ and $p'^2\le4(1-p)c$. Multiply the first by $1-p$ and the second by $p$ and add: $p'^2\le4p(1-p)(b+c)$. This is (5).

*Step 4.* Let $a=\arccos\sqrt p$, a continuous function with values in $[0,\frac\pi2]$. Where $0<a<\frac\pi2$, it is differentiable and $p'^2=4p(1-p)a'^2$, so $\lvert a'\rvert\le\sqrt{M_0}$ by (5). Let $x_1<x_2$ and, say, $a(x_1)<a(x_2)$. Let $x_1'$ be the last point of $[x_1,x_2]$ with $a\le a(x_1)$ and $x_2'$ the first point of $[x_1',x_2]$ with $a\ge a(x_2)$. Between them $a$ lies strictly between $a(x_1)$ and $a(x_2)$, hence in $(0,\frac\pi2)$. The mean value theorem on $[x_1',x_2']$ gives the claim. The case $a(x_1)>a(x_2)$ is the mirror image. $\square$

**Proof of Theorem 9.** Since $\frac\pi2\frac{Fs}{1+Fs}\in[0,\frac\pi2)$, we have $\arccos\sqrt{B_F(x)}=\frac\pi2\frac{Fs}{1+Fs}$ with $s=\sin^2x$. The square of its derivative is

$$
\Bigl(\frac\pi2\cdot\frac F{(1+Fs)^2}\cdot2\sin x\cos x\Bigr)^2=\frac{\pi^2F^2s(1-s)}{(1+Fs)^4}. \tag{7}
$$

(1) Let $M$ be bounded near $x$. If $s=0$ or $s=1$, the claimed bound is 0. Otherwise $0<p(x)<1$, and (5) says that (7) is at most $M(x)$. For the supremum we may assume that $M$ is bounded on the whole circle. If $F\le\frac13$, the claimed bound is $\le0$. If $F>\frac13$, take $s=\frac1{3F}$, where (7) equals $\pi^2F^2\cdot\frac1{3F}\bigl(1-\frac1{3F}\bigr)\bigl(\frac34\bigr)^4=\frac{27\pi^2}{256}\bigl(F-\frac13\bigr)$.

(2) First, if $p,p'\in[0,1]$ and $\lvert p-p'\rvert\le\delta$, then $\lvert\arccos\sqrt p-\arccos\sqrt{p'}\rvert\le\arcsin\sqrt\delta$. To see this write $p=\cos^2a\ge p'=\cos^2a'$ with $0\le a\le a'\le\frac\pi2$. Then $p-p'=\sin(a'+a)\sin(a'-a)\ge\sin^2(a'-a)$, because $\sin(a'+a)-\sin(a'-a)=2\cos a'\sin a\ge0$.

Let $M_0=\sup_xM(x)$, which may be assumed finite. Take $x_1=0$ and $x_2=\arcsin(1/\sqrt F)\le\frac\pi{2\sqrt F}$. At these points $\arccos\sqrt{B_F}$ is 0 and $\frac\pi4$. Lemma B gives $\frac\pi4-2\arcsin\sqrt\delta\le\sqrt{M_0}\,\frac\pi{2\sqrt F}$. The left side is positive for $\delta<\sin^2\frac\pi8$, and squaring gives the claim. $\square$

## 10. The comparison constant: Theorem 10

**Part 1.** By Theorem 1 a lock with $p\le B_F$ on the circle exists if and only if $P$ is one, that is $(1-s)^K\le G_F(s)$ for $0\le s\le1$. At $s=0$ both sides are 1. At $s=1$ the inequality holds for $K\ge1$. For $K=0$ it fails, as $G_F(s)<1$ for $s>0$, and $K_F>0$. For $0<s<1$ take logarithms. For the sequential test fix $0<s<1$ and apply Theorem 3 (i) with $q=1-s$ and $\varepsilon=G_F(s)$: $\mathbb E_v[T]\ge\ln G_F(s)/\ln(1-s)$. Take the supremum over $s$.

**Part 2.** Put $\psi=\frac\pi{2(1+y)}\in(0,\frac\pi2)$. Then $L=-2\ln\sin\psi$ and $\frac{d\psi}{dy}=-\frac2\pi\psi^2$, so

$$
L'=\frac4\pi\psi^2\cot\psi,\qquad L''=\frac{8\psi^3}{\pi^2\sin^2\psi}\,(\psi-\sin2\psi).
$$

The function $\sin2\psi-\psi$ is strictly concave on $[0,\frac\pi2]$, vanishes at 0 with derivative 1, and is negative at $\frac\pi2$. So it has exactly one zero in $(0,\frac\pi2)$, is positive before it and negative after it. As $\psi$ decreases in $y$, there is $y_1>0$ with $L''>0$ on $(0,y_1)$ and $L''<0$ on $(y_1,\infty)$. Let $N(y)=yL'(y)-L(y)$. Then $h'=N/y^2$ and $N'=yL''$. We have $N(0)=0$, and $N$ increases on $(0,y_1)$ and decreases afterwards. As $y\to\infty$, $yL'(y)\to2$ and $L(y)\to\infty$, so $N\to-\infty$. Hence $N$ has exactly one zero $y_0>0$, is positive before it and negative after it, and $h$ increases strictly up to $y_0$ and decreases strictly afterwards. At $y_0$ we have $h(y_0)=L'(y_0)$, which is the stated formula for $c$. For the decimals see Section 11.

**Part 3.** Let $r_F(s)=\frac{L(Fs)}{-\ln(1-s)}$ on $(0,1)$. It is continuous. It tends to 0 as $s\to0$, because $L(0)=L'(0)=0$ gives $L(y)=O(y^2)$, and it tends to 0 as $s\to1$. So the supremum $K_F$ is attained.

- *Monotonicity.* $L$ is strictly increasing. So $r_F(s)$ increases strictly with $F$ for fixed $s$, and so does the attained supremum.
- *Upper bound.* From $-\ln(1-s)>s$ follows $r_F(s)<F\,h(Fs)\le cF$. Use it at the point where the supremum is attained.
- *Lower bound.* For $0<t<1$ we have $\frac1t-t+2\ln t>0$, since this function vanishes at $t=1$ and has derivative $-(\frac1t-1)^2<0$ before. With $t=\sqrt{1-s}$ this says $-\ln(1-s)<\frac s{\sqrt{1-s}}$. For $F>y_0$ put $s=y_0/F$. Then $K_F\ge r_F(s)>\frac{L(y_0)}s\sqrt{1-s}=cF\sqrt{1-y_0/F}$.
- *Limit.* The lower bound gives $\limsup(cF-K_F)\le\frac{cy_0}2$. In the other direction $-\ln(1-s)\ge s+\frac{s^2}2$. With $y=Fs$ and $\epsilon=\frac1{2F}$ this gives $K_F\le F\,m(\epsilon)$, where $m(\epsilon)=\sup_{y>0}\frac{h(y)}{1+\epsilon y}$. As $h\to0$ at 0 and at $\infty$, the supremum is attained at some $y_\epsilon$. From $h(y_\epsilon)\ge m(\epsilon)\ge\frac c{1+\epsilon y_0}\to c$ and part 2 we get $y_\epsilon\to y_0$. Therefore $m(\epsilon)\le\frac c{1+\epsilon y_\epsilon}$ and

$$
cF-K_F\ge cF\,\frac{\epsilon y_\epsilon}{1+\epsilon y_\epsilon}=\frac{c\,y_\epsilon}{2(1+\epsilon y_\epsilon)}\to\frac{cy_0}2 .
$$

**Part 4.** The lower bounds are single evaluations: $r_{100}(0.0138)>70.40$ and $r_{17.61}(0.0711)>12$. For the upper bounds let $B=70.41$ or $B=12$ be the claimed bound. The interval $(0,1)$ is divided into three parts by $s_0=0.7/F$ and $s_1=1-2^{-40}$.

- For $s\le s_0$, $r_F(s)\le F\,h(Fs)\le F\,h(0.7)$, because $h$ increases on $(0,y_0)$. The value is below $B$.
- For $s_0\le s\le s_1$ the numerator and the denominator of $r_F$ increase in $s$. So $r_F\le\frac{L(Fb)}{-\ln(1-a)}$ on a cell $[a,b]$. The program finds a finite subdivision into cells with this value below $B$.
- For $s\ge s_1$, $r_F(s)\le\frac{L(F)}{-\ln(1-s_1)}<B$.

All these numbers are enclosed by interval arithmetic with outward rounding. The step from $17.60$ and $17.61$ to all $F$ uses that $K_F$ increases, and $K_{100}\in(70.40,70.41)$ gives the number 71. $\square$

## 11. Finite checks

The program [certain-acceptance-and-copy-counts.py](certain-acceptance-and-copy-counts.py) uses only the Python standard library (3.10 or later) and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/certain-acceptance-and-copy-counts.py
```

It prints one line per check and ends with `56 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 8 seconds of processor time. Random samples use one fixed seed.

"Exact" means integers, fractions and Gaussian rationals. "Interval" means integer interval arithmetic with outward rounding, written out in the program.

| Statement | Range checked | Arithmetic |
| --- | --- | --- |
| Theorem 1.1, 1.2 | 32 random effects with $d^K\le16$, positivity by elimination, 192 random states; 40 cases of equality with $d^K\le27$ | exact |
| Theorem 1.3 | the ray count for $d=2$, $K\le8$; ten states on the cone for $d=3$, $K=2$ | exact |
| Theorem 1.4, 1.5 | the mean of $\cos^{24}$, which is $676039/4194304=0.16118$; the effects of part 5 for $K=3$, $\eta=\frac15$ | exact |
| Theorem 2, Lemma A | the count for 279 pairs $(q,\varepsilon)$; for the 248 of them with $\varepsilon<1$ the optimum over all stopping laws on $0,\dots,K+12$ equals $\beta(q,\varepsilon)$ | exact, logarithms by intervals |
| Proposition 4 | $q=\frac9{25}$ with up to four states; acceptance and mean of both stopping variants, also at other states of overlap $q$; the operators of the variant for one state with $m=2$ | exact |
| Theorem 5 | 21 random triples $(\rho,E,\sigma)$ with $d\le3$; $\sigma^{\otimes K}\ge q^K\rho^{\otimes K}$; the examples of parts 4 and 5 for $K\le6$ | exact |
| Theorem 6 | the phase average for random operators, $K\le3$; the example on the circle | exact |
| Theorem 7 | for $K\le24$ and $F\in\lbrace\frac1{10},1,4,100\rbrace$ a finite difference of order $K+1$ of $G_F$ is not 0, so no operator on $K$ copies agrees with $B_F$ at the $2K+3$ angles with $\sin^2x=\frac j{K+2}$, $0\le j\le K+1$ | interval |
| Theorem 8 | the coin; acceptance and mean with finitely many indices $k$; the generating function of one index; $\cosh^2\frac\pi2$ | exact, interval |
| Theorem 8 | acceptance, mean and 6084 truncations for $F\in\lbrace\frac12,1,4,10\rbrace$ and six values of $s$; Bernstein coefficients of three truncated tests; a simulation with 48000 runs, which ignores the indices $k>20000$ | floating point |
| Lemma B | inequality (5), and the stronger bound for the Fisher information of number and verdict, for 150 random tests with real quantum memory on at most 5 copies, at three angles each | exact |
| Theorem 9.1 | the value at $s=\frac1{3F}$; the lower bound does not exceed the cost of the test of Theorem 8 | exact |
| Theorem 10 | $y_0$, $c$, $\frac{cy_0}2$; the bounds of part 4, with 3461 cells for $F=100$ and 1415 cells for $F=17.60$ | interval |
| Theorem 10.3 | the inequalities at 36 values of $F$ from $0.05$ to $10^4$; the limit at $F=10^4$ | floating point |
| table of Section 1 | all eight numbers | interval |

Only the decimals in Theorem 10, parts 2 to 4, and the table of Section 1 depend on the computation. All other checks test statements that are proved above for all values of the parameters, and they cannot replace the proofs. The samples do not cover higher dimensions, larger $K$ or tests that run without bound.

**Not settled.** The least possible worst-case mean cost of mechanism B is known only to lie between $1.04(F-\frac13)$ and $2.47F$. It is not known whether the factor $\ln(1/\delta)$ in Theorem 8 is needed when the number of copies is fixed.

## 12. Literature and what is new

- Theorem 1.1, Theorem 2 and Theorem 5.1 are standard facts about hypothesis tests that never reject the target, and about the verification of quantum states. The count $\lceil\ln\delta/\ln(1-\epsilon)\rceil$ for the projective test, with infidelity $\epsilon=1-q$ and significance level $\delta$, is stated in Section II.A of H. Zhu and M. Hayashi, *Optimal verification and fidelity estimation of maximally entangled states*, Physical Review A 99 (2019), 052346, [doi:10.1103/PhysRevA.99.052346](https://doi.org/10.1103/PhysRevA.99.052346), [arXiv:1901.09772](https://arxiv.org/abs/1901.09772). The setting is that of S. Pallister, N. Linden and A. Montanaro, *Optimal verification of entangled states with local measurements*, Physical Review Letters 120 (2018), 170502, [doi:10.1103/PhysRevLett.120.170502](https://doi.org/10.1103/PhysRevLett.120.170502), [arXiv:1709.03353](https://arxiv.org/abs/1709.03353), who ask how close local measurements come to it.
- Correlated copies as in Theorem 5.5 are the reason for a separate theory with an adversary: H. Zhu and M. Hayashi, *Efficient verification of pure quantum states in the adversarial scenario*, Physical Review Letters 123 (2019), 260504, [doi:10.1103/PhysRevLett.123.260504](https://doi.org/10.1103/PhysRevLett.123.260504), [arXiv:1909.01900](https://arxiv.org/abs/1909.01900).
- The quantity $-\ln\operatorname{Tr}S\sigma$ of Theorem 5 is the min-relative entropy of $\rho$ and $\sigma$ in N. Datta, *Min- and max-relative entropies and a new entanglement monotone*, IEEE Transactions on Information Theory 55 (2009), 2816–2826, [doi:10.1109/TIT.2009.2018325](https://doi.org/10.1109/TIT.2009.2018325), [arXiv:0803.2770](https://arxiv.org/abs/0803.2770).
- Sequential tests go back to A. Wald, *Sequential tests of statistical hypotheses*, Annals of Mathematical Statistics 16 (1945), 117–186, [doi:10.1214/aoms/1177731118](https://doi.org/10.1214/aoms/1177731118). For quantum states E. Martínez-Vargas, C. Hirche, G. Sentís, M. Skotiniotis, M. Carrizo, R. Muñoz-Tapia and J. Calsamiglia, *Quantum sequential hypothesis testing*, Physical Review Letters 126 (2021), 180502, [doi:10.1103/PhysRevLett.126.180502](https://doi.org/10.1103/PhysRevLett.126.180502), [arXiv:2011.10773](https://arxiv.org/abs/2011.10773), consider tests that reject $\rho$ with probability at most $\alpha$ and accept $\sigma$ with probability at most $\varepsilon$. Theorem 1 of their supplement is the bound $\mathbb E_\rho[T]\ge(1-\alpha)\ln\varepsilon^{-1}/D(\rho\Vert\sigma)+O(1)$ as $\varepsilon\to0$, with the relative entropy $D$. The case of this note is $\alpha=0$. For $\sigma=q\rho+(1-q)\tau$ with $S\tau=0$ one has $D(\rho\Vert\sigma)=-\ln q$, so the leading term is the $\ln\varepsilon/\ln q$ of Theorem 3. They also show that two pure states can be told apart without error at a finite mean cost. Proposition 4 is in the same spirit. Theorem 3 adds the exact optimum $\beta(q,\varepsilon)$ for every $\varepsilon$ and the version for all pure states of a given overlap.
- Producing a coin with probability $f(s)$ from coins with unknown probability $s$ is the problem of the Bernoulli factory. That some test with acceptance $G_F$ exists is known, from three theorems with different ranges of $s$.
  - M. S. Keane and G. L. O'Brien, *A Bernoulli factory*, ACM Transactions on Modeling and Computer Simulation 4 (1994), 213–219, [doi:10.1145/175007.175019](https://doi.org/10.1145/175007.175019), characterise the possible functions $f$ on sets of parameters inside $(0,1)$: $f$ is constant, or it is continuous and $\min(f,1-f)\ge\min(s,1-s)^n$ for some $n$. $G_F$ meets this condition on $(0,1)$.
  - Ş. Nacu and Y. Peres, *Fast simulation of new coins from old*, Annals of Applied Probability 15 (2005), 93–115, [doi:10.1214/105051604000000549](https://doi.org/10.1214/105051604000000549), [arXiv:math/0309222](https://arxiv.org/abs/math/0309222), show in Theorem 2 that a real-analytic $f$ with values in $(0,1)$ on a closed interval inside $(0,1)$ can be produced with an exponentially small tail of the number of tosses. This applies to $G_F$ away from $s=0$ and $s=1$.
  - H. Dale, D. Jennings and T. Rudolph, *Provable quantum advantage in randomness processing*, Nature Communications 6 (2015), 8203, [doi:10.1038/ncomms9203](https://doi.org/10.1038/ncomms9203), [arXiv:1509.06183](https://arxiv.org/abs/1509.06183), start from copies of the state $\sqrt s\,v'+\sqrt{1-s}\,v$ instead of coins. Theorem 1 of the arXiv version characterises the functions on all of $[0,1]$ that operations on single copies can produce: $f$ is continuous, takes the values 0 and 1 at finitely many points only, and approaches them there no faster than a power. $G_F$ meets this too, since its only such point is $s=0$, where $1-G_F$ vanishes to second order.

  These theorems give no estimate of the cost for $G_F$. Theorem 8 gives an explicit test for every state in every dimension, with one fixed measurement, its exact mean cost and a uniform tail. The coin with probability $\frac{Fs}{1+Fs}$ and mean cost $\frac F{1+Fs}$ is the logistic Bernoulli factory of M. Huber, *Optimal linear Bernoulli factories for small mean problems*, Methodology and Computing in Applied Probability 19 (2017), 631–645, [doi:10.1007/s11009-016-9518-3](https://doi.org/10.1007/s11009-016-9518-3), [arXiv:1507.00843](https://arxiv.org/abs/1507.00843), Section 2.
- Inequality (5) is of Cramér–Rao type. The classical sequential version is due to J. Wolfowitz, *The efficiency of sequential estimates and Wald's equation for sequential processes*, Annals of Mathematical Statistics 18 (1947), 215–230, [doi:10.1214/aoms/1177730439](https://doi.org/10.1214/aoms/1177730439). The bound of the information of a measurement by the metric on quantum states is due to S. L. Braunstein and C. M. Caves, *Statistical distance and the geometry of quantum states*, Physical Review Letters 72 (1994), 3439–3443, [doi:10.1103/PhysRevLett.72.3439](https://doi.org/10.1103/PhysRevLett.72.3439). Lemma B proves the combination needed here directly. It allows joint measurements and memory between the copies. For coins, Proposition 23 of Nacu and Peres says that a bounded mean number of tosses on a closed interval inside $(0,1)$ makes $f$ Lipschitz there. Lemma B is a version of this for quantum states with an explicit constant.
- Theorem 6 is a routine use of phase averaging and Bernstein polynomials. For a fixed number of coin tosses the polynomials with Bernstein coefficients in $[0,1]$ appear in the same role in Proposition 3 of Nacu and Peres.

Specific to the question of the book are the impossibility statement for mechanism B (Theorem 7), the explicit test with its cost and tail (Theorem 8), the lower bound for it (Theorem 9) and the comparison constant with its second term (Theorem 10). A short search found no source for these statements, nor for the criterion in Theorem 1.3, for Theorem 1.5 or for the exact value $\beta(q,\varepsilon)$. No claim of priority is made. Apart from the opening probability of mechanism A linked in Section 1, nothing in this note has been checked by a proof assistant.
