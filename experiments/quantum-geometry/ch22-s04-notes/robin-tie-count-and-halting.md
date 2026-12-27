# Ties between adjacent frames are rare, and a reader that may abstain always halts

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the paragraph after the reciprocal-power lemma: at most $O(\sqrt X/\ln X)$ tie integers lie in $[1,X]$; with fair ordered digits whose direction is erased, some compatible address meets a tie from depth $T$ on with probability $O(4^{-T})$; a halting reader that may answer "undetermined" exists, and at ten frames its abstention probability is below $0.000551$.

## 1. Definitions

$C=e^\gamma$, $h=\ln64$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, and $\operatorname{odd}(n)$ is the odd part of $n$. A *tie* is an integer $N>5040$ with $R(64N)=R(N)$. Let $\mathcal T$ be the set of ties.

From $D(64N)=(2-2^{-v_2(N)-6})D(\operatorname{odd}N)$ and $D(N)=(2-2^{-v_2(N)})D(\operatorname{odd}N)$,

$$
R(64N)-R(N)=C\ln\Bigl(1+\frac h{\ln N}\Bigr)-B_N,\qquad B_N=\frac{63}{64}\,2^{-v_2(N)}D(\operatorname{odd}N). \tag{1}
$$

So $N$ is a tie exactly when $B_N=C\ln(1+h/\ln N)$. $B_N$ is a positive rational number. We use $D(m)=\sum_{e\mid m}1/e\le1+\ln m$.

## 2. Odd parts of ties are multiplicatively independent

**Theorem 1.** If $N_1,\dots,N_s\in\mathcal T$ are distinct and $\prod_i\operatorname{odd}(N_i)^{z_i}=1$ with integers $z_i$, then all $z_i=0$.

*Proof.* A power of two $N=2^a>5040$ is no tie: $a\ge13$ and $C\ln(1+6/a)>6/(a+6)>2^{-a}>B_N$. So each $N_i$ has an odd prime factor, and $\log_{64}N_i$ is irrational. The right side of (1) at a tie, $C\ln(1+h/\ln N)$, is strictly decreasing in $N$, so the $B_{N_i}$ are distinct. Choose a positive rational $q$ with $B_{N_i}=qm_i$ for distinct positive integers $m_i$, and put $u=e^{q/C}>1$. The tie equation gives $1+h/\ln N_i=u^{m_i}$, that is
$$
\log_{64}N_i=\frac1{u^{m_i}-1}.
$$
If $u$ were algebraic, $\beta=\log_{64}N_1$ would be algebraic and irrational, and $64^\beta=N_1$ would be transcendental by the Gelfond–Schneider theorem (A. O. Gelfond and Th. Schneider, 1934; original not checked). So $u$ is transcendental. The functions $1$ and $(T^m-1)^{-1}$, $m\ge1$, are linearly independent over $\mathbb Q$ in $\mathbb Q(T)$; this is the frozen Lean lemma `D5/S3/Arith/FunctionField/ReciprocalPowerIndependence.linear_independent_reciprocal_powers` cited in the book. A nonzero rational function cannot vanish at a transcendental number, so $1,\log_{64}N_1,\dots,\log_{64}N_s$ are linearly independent over $\mathbb Q$. Write $N_i=2^{a_i}o_i$. Taking logarithms in $\prod o_i^{z_i}=1$ gives $\sum_iz_i\log_{64}N_i=\sum_iz_ia_i/6$, so every $z_i=0$. $\square$

In particular distinct ties have distinct odd parts.

## 3. Counting ties

**Theorem 2.** $\#(\mathcal T\cap[1,X])=O(\sqrt X/\ln X)$.

*Proof.* *Smooth ties.* If every odd prime factor of a tie is at most $\sqrt X$, its exponent vector lies in $\mathbb Z^{\pi(\sqrt X)}$. By Theorem 1 these vectors are linearly independent, so there are at most $\pi(\sqrt X)=O(\sqrt X/\ln X)$ such ties.

*Other ties.* Otherwise $N=2^amp$ with an odd prime $p>\sqrt X$, and $p$ occurs once because $p^2>X\ge N$; here $m$ is odd and $p\nmid m$. The tie equation reads
$$
f(p):=\frac{\ln(1+h/\ln(2^amp))}{1+1/p}=\frac{63\,D(m)}{64\,C\,2^a}.
$$
Fix $a,m$ and put $s=\ln(2^amp)$. As a function of $\ln p$, the logarithm of the numerator has derivative $-h/[s(s+h)\ln(1+h/s)]<-1/(s+h)$, because $\ln(1+h/s)<h/s$. The logarithm of the denominator has derivative $-1/(p+1)$. So $f$ strictly decreases once $p+1>s+h$, which holds for $p>\sqrt X$ and $s\le\ln X$ when $X$ is large. Each pair $(a,m)$ therefore gives at most one $p$. Next, $D(m)\ge1$ and $\ln(1+y)<y$ give $\tfrac{63}{64}2^{-a}<Ch/\ln N$, so $2^a>63\ln N/(64Ch)\ge63\ln X/(128Ch)$, using $\ln N\ge\ln p>\tfrac12\ln X$. Finally $m\le N/(2^ap)<\sqrt X/2^a$. Summing $\sqrt X/2^a$ over $2^a\gg\ln X$ gives $O(\sqrt X/\ln X)$. $\square$

## 4. Ties on the rays of one depth

At depth $t$ the ordered addresses are the integers $H\in[X,2X)$ with $X=64^t$ (the sentinel 1 followed by $t$ digits). Suppose $N=zH$ with $z=64^j$ is a tie. Then $z\le2^{v_2(N)}$, and the tie equation with $\ln(1+y)>y/(1+y)$ gives

$$
z\le2^{v_2(N)}<\frac{63}{64Ch}\,D(\operatorname{odd}H)\,(\ln N+h)<(1+\ln H)(\ln H+\ln z+h), \tag{2}
$$

using $63/(64Ch)<1$ and $D(\operatorname{odd}N)=D(\operatorname{odd}H)\le1+\ln H$. With $\ln H<\ln2+th$ this gives $z<(6t+2)(6t+7+\ln z)$. Put $d=6t+8$ and $z_0=4d^2$. Then $z_0$ violates this inequality, and $z-(6t+2)\ln z$ increases for $z>6t+2$, so $z<z_0$. Hence every tie on a ray of depth $t$ satisfies
$$
N<Y:=8X(6t+8)^2. \tag{3}
$$
For a fixed $t$ the intervals $[64^jX,2\cdot64^jX)$ are disjoint, so each $N$ lies on the ray of at most one address $H$. By Theorem 2 at most $O(\sqrt{Y}/\ln Y)=O(8^t)$ addresses of depth $t$ have a tie on their ray.

## 5. Probability

Draw the $t$ digits independently and uniformly from the 64 ordered digits. The ray of the true address has a tie with probability $O(8^t)/64^t=O(8^{-t})$. Now erase the direction of each frame, so that a frame records only the unordered pair of its two labels. Each record is compatible with at most $2^t$ ordered words. The record is *bad* if some compatible address has a tie on its ray. For each of the $O(8^t)$ tie addresses $H$, the probability that the drawn word has the same record as $H$ is at most $2^t/64^t$. So a bad record occurs with probability $O(8^t2^t/64^t)=O(4^{-t})$. Summing over $t\ge T$ gives $O(4^{-T})$. By the Borel–Cantelli lemma, almost every infinite random path has only finitely many bad prefixes. From some depth on, the exact minimum position of every compatible address is then found in finite time: the two-candidate rule of [the single-endpoint note](single-endpoint-ray-error.md) leaves two frames, and refining rational intervals decides their nonzero difference.

## 6. A reader that always halts

Let $t\ge2$, $X=64^t$, $Y$ as in (3), $S=\lceil\sqrt Y\rceil$, $L=\lfloor\log_2Y\rfloor$ and

$$
K=\pi(S)+\sum_{a\ge0,\ 2^a\le S,\ 52\cdot2^a>L}\Bigl\lfloor\frac S{2^a}\Bigr\rfloor .
$$

**Lemma.** At most $K$ addresses of depth $t$ have a tie on their ray.

*Proof.* By (3) every relevant tie is below $Y$. Redo section 3 on $[1,Y]$ with $S$ in place of $\sqrt X$. Ties whose odd primes are all at most $S$ number at most $\pi(S)$. Otherwise $N=2^amp$ with $p>S\ge\sqrt Y$, which occurs once. The program checks $S+1>\ln Y+h$ for $t=2,\dots,200$, and the difference grows with $t$, so $p+1>\ln N+h$ and the uniqueness argument applies. From $C<2$, $h<6$ and $\ln2>1/2$ we get $128Ch/63<26$, so $2^a>\ln Y/26>L/52$. Also $2^a\le Y/p<Y/S\le S$ and $m<Y/(2^aS)\le S/2^a$. $\square$

**The reader.** List all legal ordered addresses of depth $t$, compute their one or two candidate frames, and refine rational enclosures of all candidate differences in parallel. Stop as soon as at most $K$ addresses remain undecided. This happens, because every nonzero difference is eventually signed and at most $K$ differences vanish. For an input record, answer "undetermined" if some compatible branch is still undecided, and otherwise return each branch with its proven unique minimum. The reader needs unbounded classical arithmetic space and can be very slow.

**Abstention.** Under fair ordered sampling with erased directions, the reader abstains with probability at most $\min(1,K\,2^t/X)$. Since $\pi(S)\le S$ and the dyadic sum is at most $2S$, $K\le3S$. At $t=10$, $S=206516033999$ and $3S\cdot2^{10}/64^{10}\approx0.0005503<0.000551$. This is an upper bound from the counting argument; no trajectories were sampled.

## 7. What the program checks

`robin-tie-count-and-halting.py` (python-flint 0.9.0) checks every numerical inequality used above: $63/(64Ch)<1$, $128Ch/63<26$, the bounds $1+\ln(2\cdot64^t)\le6t+2$ and $\ln(2\cdot64^t)+h\le6t+7$, the violation at $z_0$, the inequality $S+1>\ln Y+h$, and the numbers $Y$, $S$, $L$ and the abstention bound at $t=10$. It prints `PASS 10 checks`. The theorems themselves are proved above and use no computation.

First posted as a discussion comment on the book repository.
