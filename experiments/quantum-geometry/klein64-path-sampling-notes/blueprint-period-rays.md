# Robin's inequality on the zero-padded rays of short blueprint periods

Supports one passage of section 39.11 of *Geometric Intuition for Quantum Computing*: "start from the sentinel $1$ with offset $0$ and repeat any blueprint word of at most five frames; cut at any frame and append any number of arithmetic zero gates; every endpoint above $5040$ satisfies Robin's inequality strictly". The proof below uses neither the Riemann hypothesis nor Robin's theorem.

## 1. Words, offsets and periods

A blueprint gate $g\in\{0,\dots,63\}$ has three base-4 digits $b$. With current vertex offset $c\in\{0,1,2\}$, a digit $b=0$ writes the arithmetic digit $3$ and keeps $c$; a digit $b\in\{1,2,3\}$ sets $c\leftarrow c+b-1\bmod3$ and writes the new $c$. Three digits form one arithmetic gate. Starting a segment at offset $s$ instead of $0$ adds $s$ modulo $3$ to every corner digit and leaves the centres, so a pass of a word $W$ of $h$ frames shifts the offset by a constant $\tau(W)$. Repeating $W$ from offset $0$ therefore gives an arithmetic period of $d=h$ gates if $\tau=0$ and $d=3h$ gates otherwise; the period ends at offset $0$.

Write $q_0=1$ and $q_{t+1}=64q_t+G_t$, where $G_t$ is the $t$-th arithmetic gate. The endpoints of the passage are $n=64^kq_t$ with $t,k\ge0$.

## 2. The address never contains $64^d+1$

Put $A=64^d$ and $M=A+1$. Fix a phase $0\le r<d$. Let $L$ be the value of the first $r$ gates of the period and $U$ the value of the remaining $d-r$ gates, both in base $64$. Then $q_r=x=64^r+L$, and one more period maps $q\mapsto Aq+B$ with $B=64^rU+L$. Since $A\equiv-1\pmod M$, the residues of $q_{r+jd}$ alternate between $x$ and $B-x=64^r(U-1)$. Here $0<x<2\cdot64^{d-1}<M$. The last base-4 digit of the period is $0$ (a corner returning to offset $0$) or $3$ (a centre), so $U\not\equiv1\pmod4$, $U\ne1$ and $0<|U-1|<M$. As $64$ is prime to $M$, neither residue is $0$, and multiplying by $64^k$ keeps it nonzero. Hence $M\nmid n$ for every endpoint, and $S\nmid n$ for every divisor $S$ of $M$ that divides neither $x$ nor $U-1$ in any phase.

## 3. A missing small prime power forces a positive margin

**Lemma.** *Let $S$ be odd and prime to $3$, with every prime power $p^b\parallel S$ at most $300000$. If $n>5040$ and $S\nmid n$, then $\sigma(n)/n<e^\gamma\ln\ln n$.*

*Proof.* Put $D(n)=\sigma(n)/n$ and $y=\ln\ln n$. If $y\le30$, then $n\le\exp(e^{30})<10^{10^{13.11485}}$, and Morrill and Platt verified Robin's inequality for all $5040<n\le10^{10^{13.11485}}$ (*Robin's inequality for 20-free integers*, Integers 21 (2021), #A28, Theorem 5).

Let $y>30$ and suppose $D(n)\ge e^\gamma y$. Choose $p^b\parallel S$ with $e=v_p(n)<b$. Then $p\ge5$, $p^{e+1}\le300000$, and
$$
\delta=\frac{D(pn)}{D(n)}-1=\frac{p-1}{p(p^{e+1}-1)}>\frac{1-1/p}{p^{e+1}}\ge\frac{4/5}{300000}.
$$
Axler proved $D(m)<e^\gamma\ln\ln m\,(1+0.0094243/(\ln\ln m)^3)$ for every positive integer $m$ outside a finite set whose largest element is $5040$ (*On Robin's inequality*, Ramanujan J. 61 (2023), Theorem 2, [doi:10.1007/s11139-022-00683-0](https://doi.org/10.1007/s11139-022-00683-0); Theorem 1.3 of arXiv:2110.13478). Apply it to $m=pn>5040$ and put $Y=\ln\ln(pn)\ge y$:
$$
(1+\delta)y\le\frac{D(pn)}{e^\gamma}<Y+\frac{0.0094243}{Y^2}\le Y+\frac{0.0094243}{y^2}.
$$
Since $Y-y=\ln(1+\ln p/\ln n)\le e^{-y}\ln p$ and $\ln p<12.62$,
$$
\delta<\frac{12.62\,e^{-30}}{30}+\frac{0.0094243}{30^3}<3.5\cdot10^{-7}<\frac{4/5}{300000},
$$
a contradiction. $\square$

## 4. Periods of at most five frames

**Theorem.** *For every $h\le5$, every word $W\in\{0,\dots,63\}^h$ and all $t,k\ge0$, the endpoint $n=64^kq_t$ satisfies $\sigma(n)/n<e^\gamma\ln\ln n$ whenever $n>5040$.*

*Proof.* By section 2 and the lemma it suffices to name, for each word, a divisor $S$ of $64^d+1$ as in the lemma that divides no address of the ray. Every $64^d+1$ is odd and $\equiv2\pmod3$.

- If $\tau(W)=0$, then $d=h$, and the prime powers of $64^h+1$ for $h\le5$ are at most $1321$: $65=5\cdot13$, $4097=17\cdot241$, $262145=5\cdot13\cdot37\cdot109$, $16777217=97\cdot257\cdot673$, $1073741825=5^2\cdot13\cdot41\cdot61\cdot1321$. Take $S=64^h+1$.
- If $\tau(W)\ne0$ and $h\le3$, then $d=3h$ and the largest prime factors of $64^3+1$, $64^6+1=17\cdot241\cdot433\cdot38737$ and $64^9+1=5\cdot13\cdot37\cdot109\cdot246241\cdot279073$ are at most $279073$, all to the first power. Take $S=64^{3h}+1$.
- If $\tau(W)\ne0$ and $h=4,5$, take $S_4=97\cdot257\cdot577\cdot673\mid64^{12}+1$ and $S_5=13\cdot37\cdot41\cdot61\cdot109\cdot181\cdot1321\cdot54001\mid64^{15}+1$. By section 2 it remains to check that $S_h$ divides no $x=64^r+L$ and no $U-1$, over all such words and all $3h$ phases. These are $11\,184\,810\cdot24=268\,435\,440$ cases for $h=4$ and $715\,827\,882\cdot30=21\,474\,836\,460$ cases for $h=5$, and none is divisible by $S_h$. $\square$

**The count.** Split $W=W_1W_2$ with $|W_1|=\lfloor h/2\rfloor$. Fix the shifts $\tau_1,\tau_2$ of the halves with $\tau=\tau_1+\tau_2\not\equiv0$. In pass $i=0,1,2$ the half $W_1$ starts at offset $i\tau$ and $W_2$ at $i\tau+\tau_1$, so each half determines its own gates in all three passes, at fixed positions of the period. The two halves occupy disjoint positions, so $L=L_1+L_2$ and $U=U_1+U_2$ for every phase. For each phase and each of the two conditions, the program tabulates the residues that $W_1$ needs and looks up every $W_2$ in the table. The number of matches is the number of divisible cases.

## 5. What the program checks

`blueprint-period-rays.py` (plain Python 3, about ten seconds) factors $64^h+1$ for $h\le5$ and $64^{3h}+1$ for $h\le3$ by trial division and checks the prime-power bounds. It checks that $S_4$ and $S_5$ are squarefree products of primes in $[5,300000]$ that divide $64^{12}+1$ and $64^{15}+1$, and that periods end in the digit $0$ or $3$. It compares the split count with full enumeration for $h=2$ with modulus $17$ ($2730$ words, $1811$ divisible cases) and for $h=3$ with modulus $481$ ($174\,762$ words, $5671$ cases), and it compares the split values with direct values on sampled words. It runs the count for $S_4$ and $S_5$ and finds no divisible case. It checks the numerical inequalities of the lemma. It prints `PASS 18 checks`.

First posted as discussion comments on the book repository.
