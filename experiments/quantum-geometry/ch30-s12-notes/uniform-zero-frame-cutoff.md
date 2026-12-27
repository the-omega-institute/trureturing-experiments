# How many zero-frame endpoints keep a whole layer distinguishable

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the sentence that keeping the endpoints $k=0,\dots,K$ preserves the largest reading gap of every pair of addresses of the layer to absolute precision $e^\gamma/(6t)$, and that the least $K$ is $2$ for $3\le t\le23$ and $3$ for $24\le t\le64$.

## Setting

Let $C=e^\gamma$ and $R(n)=C\ln\ln n-\sigma(n)/n$. For a depth $t\ge3$ the layer is $64^t\le q<2\cdot64^t$. For two addresses $u<v$ of the layer put $f_k=R(64^kv)-R(64^ku)$ and

$$
E(t,K)=\max_{u<v}\Bigl(\sup_{k\ge0}|f_k|-\max_{0\le k\le K}|f_k|\Bigr).
$$

The claim is that the least $K$ with $E(t,K)\le C/(6t)$ is $K_t=2$ for $3\le t\le23$ and $K_t=3$ for $24\le t\le64$. Since $E(t,K)$ does not increase with $K$, it suffices to show $E(t,K_t)<C/(6t)<E(t,K_t-1)$.

## The two-ray difference

Write $n=2^am$ with $m$ odd, $H(n)=2\sigma(m)/m$ and $d_n=H(n)/2^{a+1}$. Then $\sigma(n)/n=(2-2^{-a})\sigma(m)/m=H(n)-d_n$. Appending a zero frame multiplies $n$ by $64$ and raises $a$ by $6$, so $\sigma(64^kn)/(64^kn)=H(n)-d_n64^{-k}$. Write $y=\log_{64}u$ and $\delta=\log_{64}(v/u)\in(0,1/6)$. Since $\ln\ln(64^kv)-\ln\ln(64^ku)=\ln(1+\delta/(k+y))$,

$$
f_k=f_\infty+\mathrm{ex}(k),\qquad f_\infty=H(u)-H(v),\qquad \mathrm{ex}(k)=C\ln\Bigl(1+\frac{\delta}{k+y}\Bigr)+d\,64^{-k},\qquad d=d_v-d_u .
$$

This is the function `ray_pair` of the replay `../replay/robin-earliest-frame-readout.py`, which also checks it against direct evaluation of $R$ at depth three. Each $d_n$ lies in $(0,H(n)/2]$.

## Upper bound for every pair

Let $P$ be the largest primorial $2\cdot3\cdot5\cdots$ with $P\le4\cdot64^t$. For an address $q=2^am$ of the layer, $\sigma(m)/m\le m/\varphi(m)$, so $H(q)\le2m/\varphi(m)=2m/\varphi(2m)$ with $2m<4\cdot64^t$. The maximum of $N/\varphi(N)$ over $N\le4\cdot64^t$ is attained at a primorial, so $H(q)\le P/\varphi(P)$, and each $|d|\le P/(2\varphi(P))$.

For $j>K$, $|f_j|-\max_{k\le K}|f_k|\le|f_j|-|f_K|\le|f_j-f_K|$. Since $\delta<1/6$ and $y\ge t$,

$$
|f_j-f_K|\le C\ln\Bigl(1+\frac{1}{6(t+K)}\Bigr)+\frac{P}{2\varphi(P)}\,64^{-K}.
$$

So $E(t,K)$ is at most the right side.

## Lower bound from one pair

Take $u=64^t$, so $H(u)=2$ and $d_u$ is negligible, and an odd $v$ in the layer. If $d>0$ then $\mathrm{ex}$ strictly decreases. If moreover $f_0<0$, then $f_k$ strictly decreases from a negative value to $f_\infty$, so $|f_k|$ strictly increases to $|f_\infty|$. For this pair the truncation loss at $K$ is exactly

$$
|f_\infty|-|f_K|=f_K-f_\infty=\mathrm{ex}(K),
$$

and $E(t,K)\ge\mathrm{ex}(K)$.

The program chooses $v$ as an odd multiple of $A=\operatorname{odd}\operatorname{lcm}(1,\dots,w)$ just below $2\cdot64^t$, for the largest few $w$ with $A<2\cdot64^t$, and keeps the first one with $d>0$, $f_0<0$ and $\mathrm{ex}(K_t-1)>C/(6t)$. At depth $24$ it uses the witness of the replay,

$$
v=44600888556964893401705281030205912338300875 .
$$

## Computation

The program `uniform-zero-frame-cutoff.py` checks both bounds with 220-bit Arb balls for every $t$ from $3$ to $64$, which is 62 checks. The ratio of the upper bound to $C/(6t)$ is largest at $t=23$ (below $0.99713$) on the first range and at $t=64$ (below $0.95824$) on the second. The ratio of the witness loss to $C/(6t)$ is smallest at $t=24$ (above $1.00010906$).

First posted as a discussion comment on the book repository.
