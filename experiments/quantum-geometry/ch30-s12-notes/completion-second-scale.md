# The second scale of ray margins with few free frames

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "when the number of free frames is $s=(\ln t)^{a+o(1)}\ge1$, $a\ge0$ ... read the first $t-s$ frames from the same measured direction, fill the end with the gates $4,8$ and prescribe the last gate; take the least margin $m_t$ over all these completions and all zero-gate descendants. With $A_t=e^\gamma\ln(t\ln64)$, for almost every direction the lower limit of $(A_t-m_t)/(e^\gamma\ln\ln t)$ is $a$ and the upper limit is $\max(1,a)$ ... with no free frames the limits are $0,1$", together with the explanation that follows it.

Lemma numbers refer to [the lemma note](direction-ergodic-lemmas.md); the running-maximum note is [here](running-divisor-maximum.md), and the two-gate covering is Lemma 1 and §2 of [the extremal-ray note](two-gate-extremal-rays.md).

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $H(n)=2D(\operatorname{odd}n)$. At depth $t$ the first $t-s$ frames are those of the measured direction; a completion writes the last $s$ frames with gates $4,8$, the last one equal to a prescribed $e\in\{4,8\}$ (no completion if $s=0$). Let $B_t=\max_hH(h)$ over the completed addresses $h$, so $64^t\le h<2\cdot64^t$.

**The scale.** As in §0 of the running-maximum note, $\ln\ln(64^kh)\ge\ln(t\ln64)$ and $D(64^kh)=(2-2^{-6k-v_2(h)})D(\operatorname{odd}h)<H(h)$, while at $k=\lceil\log_{64}(t\ln t)\rceil$ the ruler moves by $O((\ln t)/t)$ and $H(h)-D(64^kh)\le2^{-6k}D(\operatorname{odd}h)=O(1/t)$. So
$$A_t-m_t=B_t+O((\ln t)/t).$$
Reading only the raw address $h$ instead of its ray, $D(h)=2(1-2^{-v_2(e)-1})D(\operatorname{odd}h)$, so the second term is multiplied by $1-2^{-(v_2(e)+1)}$. It remains to show $\liminf B_t/(C\ln\ln t)=a$ and $\limsup B_t/(C\ln\ln t)=\max(1,a)$ almost surely.

## 1. Upper bounds

**Lemma P (initial cells shrink).** There is $b>0$ such that, for every $L$, with $\lambda$-probability $1-O((\ln L)/L)$, every initial cylinder $U$ of $\ell\ge L$ frames has $\lambda(U)\le e^{-b\ell}$.

*Proof.* The first substep of every segment has conditional probability at most $9/16$ (Lemma 2.3; every segment starts at $\kappa\le3$), so $\lambda(U)\le(9/16)^m$ when $m$ segments have ended within $U$. For $J\le\ell<2J$ take $m=\lfloor c_1J\rfloor$. As in the proof of Lemma 5, some segment among the first $m$ exceeds $J$ substeps with probability $O(m/J^2)$, and otherwise the truncated lengths sum to more than $3J$ with probability $O(m\ln J/J^2)$ by Chebyshev, for $c_1$ small. Outside these events every $U$ with $J\le\ell<2J$ has $\lambda(U)\le(9/16)^{c_1J}\le e^{-b\ell}$. Summing $O((\ln J)/J)$ over $J=2^iL$ gives the claim. $\square$

Every cell after $\ell$ frames has $\kappa\le3\ell+1$, since a corner raises $\kappa$ by at most one and a centre resets it to at most $2$ (Lemma 2). So by Lemma 3, for an initial word $U$ followed by a word $V$,
$$\lambda(UV)\le(3\ell+1)^3\lambda(U)\lambda(V),\tag{1}$$
where $\lambda(V)$ is the area of $V$ read from the root.

**Proposition U.** Fix $\beta>\eta>a$. Call $t$ exceptional if some completion of the measured prefix by *any* $s$ frames has $H(h)>\beta C\ln\ln t$. If $\eta>1$, almost surely only finitely many $t$ are exceptional; for any $\eta>a$, only finitely many $t_j=\lfloor\exp(2^j)\rfloor$ are.

*Proof.* Put $P_0=(\ln t)^\eta$. By Mertens, the odd primes up to $P_0$ give $H\le(\eta+o(1))C\ln\ln t$, and primes above $t^2$ change $\ln H$ by $O(t/t^2)$. So an exceptional $h$ has $\sum_{p\mid h,\ P_0<p\le t^2}1/(p-1)\ge c_0=\frac12\ln(\beta/\eta)$ for large $t$. Split $(P_0,t^2]$ into dyadic intervals $[P,2P)$. If each held fewer than $K_P=\lceil cP/(\ln P)^{3/2}\rceil$ prime divisors of $h$, the sum would be $O(c/\sqrt{\ln P_0})+o(1)<c_0$. So some interval holds $K=K_P$ of them; let $d$ be their product. There are at most $2^{\pi(2P)}=e^{O(P/\ln P)}$ choices of $d$ for this interval. Since $d\ge P^K$ and $d\le h<2\cdot64^t$, $P=O(t\sqrt{\ln t})$.

Put $w=\lfloor K\log_{64}P\rfloor$, so $64^w\le d$, and $\ell=\min(w,t-s)$. Split the frames into the first $\ell$ ($U$), the rest of the measured prefix ($V$) and the completion ($W$). Given $d,V,W$, the address is $h=64^{t-\ell}h_U+c$ with $c$ fixed and $h_U$ in an interval of $64^\ell\le d$ consecutive integers; as $d$ is odd, $d\mid h$ fixes $h_U$, hence $U$. By (1), on the event of Lemma P the measured prefix equals $UV$ with probability at most $(3\ell+1)^3e^{-b\ell}\lambda(V)$, and $\sum_V\lambda(V)=1$. So the exceptional mass from this interval is at most
$$e^{O(P/\ln P)}\cdot64^s\cdot(3\ell+1)^3e^{-b\ell}.$$
Here $w\asymp P/\sqrt{\ln P}$. If $w\le t-s$, then $\ell=w$ and $P/\ln P=o(w)$. Otherwise $\ell=t-s\ge t/2$ and $P/\ln P=O(t/\sqrt{\ln t})=o(t)$. And $s=(\ln t)^{a+o(1)}=o(\ell)$ because $\ell\gg P_0/\sqrt{\ln P_0}$ and $\eta>a$. So the bound is at most $e^{-b'\ell}\le\exp(-b''(\ln t)^\eta/\sqrt{\ln\ln t})$, and the $O(\ln t)$ intervals add a factor $O(\ln t)$.

If $\eta>1$, this is summable over $t$; along $t_j$, $\ln t_j\approx2^j$ makes it summable for every $\eta>0$. The event of Lemma P is needed only for $L=L(T)=c(\ln T)^\eta/\sqrt{\ln\ln T}$, and it fails with probability $o(1)$. So the probability of an exceptional $t\ge T$ tends to $0$, and these events decrease in $T$. $\square$

Letting $\beta\downarrow\eta\downarrow\max(1,a)$, and $\beta\downarrow\eta\downarrow a$ along $t_j$, gives $\limsup B_t/(C\ln\ln t)\le\max(1,a)$ and $\liminf B_t/(C\ln\ln t)\le a$. For $s=0$ the same proof applies with no completion; for $a=0$ it gives lower limit $0$.

## 2. Lower bounds

*Every layer reaches $a$.* Let $a>0$ and $x=\lfloor s/(\ln s)^2\rfloor$. By Lemma 1 and §2 of the extremal-ray note, gates $4,8$ with a prescribed last gate reach every residue modulo $N=\operatorname{odd}\operatorname{lcm}(1,\dots,x)$ in $O(x\ln x)=o(s)$ frames, so some completion has $N\mid h$. Then $B_t\ge2D(N)=(1+o(1))C\ln x=(a-o(1))C\ln\ln t$ by Mertens, as in (1) of the running-maximum note. For $a=0$, $B_t\ge2$ suffices.

*Peaks when $a<1$.* Let $0\le a<1$ (or $s\equiv0$). At a frame boundary $T$ with $\kappa\le5$, set $t=T+\lfloor\ln T/16\rfloor$ and fix one legal two-gate word for the last $s(t)$ frames; this is one of the completions over which $B_t$ is a maximum. The $L=t-s(t)-T\sim\ln T/16$ measured frames between them can make the whole address divisible by $M=\operatorname{odd}\operatorname{lcm}(1,\dots,\lfloor\ln T/100\rfloor)$: $M$ is odd, so the fixed tail determines the required residue of the middle address, and $64^L\ge M$ for large $T$. The cell of that middle word has area at least $2^{-9L}$ from the root (the largest column sum at most doubles at each substep, and the determinant is at least one). By Lemma 3 its conditional probability is at least $2^{-9L}/125\ge T^{-0.4}$ for large $T$. Balanced frame boundaries have positive lower density (proof of Proposition B of the running-maximum note), so up to depth $n$ one can run $\gg n/\ln n$ non-overlapping trials, each decided before the next starts. Their conditional success probabilities have a divergent sum, so by the conditional Borel–Cantelli lemma infinitely many succeed. At a success $B_t\ge2D(M)=(1+o(1))C\ln\ln t$. For $s\equiv0$ the same argument applies to the actual address.

Together with §1 this gives the lower limit $a$ and the upper limit $\max(1,a)$; for $a\ge1$ both lower bounds give $a$. For example $s=\lfloor\sqrt{\ln t}\rfloor$ gives $1/2$ and $1$, and $s=\lfloor(\ln t)^2\rfloor$ gives $2$. The statements hold for $\lambda$-almost every direction, hence for the conditioned Born law of every qubit state. $\square$

## What the program checks

`completion-second-scale.py` uses only the Python standard library and runs in under a second. It checks:

- the identity $D(64^k2^bu)=(2-2^{-6k-b})D(u)$ on a range of odd $u$;
- the loss $2^{-6k}\le1/(t\ln t)$ at $k=\lceil\log_{64}(t\ln t)\rceil$;
- the raw-address factors $7/8$ and $15/16$ for $e=4,8$;
- the dyadic weight sum $\sum_{k\ge k_0}(k\ln2)^{-3/2}\le2(\ln2)^{-3/2}(k_0-1)^{-1/2}$ for several $k_0$;
- the exponents of the peak trials: $9\ln2/16<0.4$ and $1.04/100<\ln64/16$, so that $2^{-9L}/125\ge T^{-0.4}$ and $64^L\ge M$ for large $T$;
- that $\lambda(U)\le(9/16)^m$ along random paths, counting segment ends exactly.

It prints `PASS 6 checks`.
